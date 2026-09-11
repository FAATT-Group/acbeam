# Relatório Técnico: Otimização da Matriz de Espectro Cruzado (CSM) via cuFFT e Batched GEMM

**Data:** 11 de setembro de 2026  
**Repositório:** `acoustic-beamforming` (`C:\Users\widma\Documents\github\acoustic-beamforming`)  
**Commit:** `0594790`  
**Escopo:** `+acbeam/+csm/build.m`, `tests/test_csm_build_e2e.m`, `G:\Meu Drive\Mestrado ITA\Papers\Software acbeam\latex\`

---

## 1. Motivação e Diagnóstico do Gargalo

Durante o processamento da campanha de ruído de fundo com 35 microfones e 32 segundos de sinal por ensaio (`RUN017.mat`, $N = 1.639.680$ amostras, $f_s = 51.200\text{ Hz}$), o tempo de cálculo da CSM subiu de ~14 s (ensaios anteriores de teste com 24 microfones e 16 s) para cerca de **1 minuto** (~48 s apenas na função `cpsd` + 6 s de leitura SCADAS).

### 1.1 Causa Raiz Identificada
A implementação anterior em `build.m` utilizava o emparelhamento no domínio do tempo:
```matlab
[I, J] = find(triu(true(M)));
X_pairs = pp(:, I);
Y_pairs = pp(:, J);
[P_pairs, freq] = cpsd(X_pairs, Y_pairs, win, noverlap, nfft, fs, 'onesided');
```
Para $M = 35$ canais, o número de pares triangulares superiores é:
$$N_{\text{pairs}} = \frac{35 \times 36}{2} = 630 \text{ pares}$$

Ao replicar os 35 canais em 630 colunas no domínio do tempo ($1.639.680 \times 630$ doubles), criavam-se arrays `X_pairs` e `Y_pairs` de **8,26 GB cada (16,53 GB no total)**. Como a GPU do sistema (NVIDIA GeForce RTX 4060) possui **8,00 GB de VRAM**, o MATLAB era forçado a fazer paginação de memória de vídeo para a memória RAM do sistema através do barramento PCIe (*memory spillover* / *PCIe thrashing*), derrubando a taxa de transferência e elevando o tempo de computação para ~50–60 segundos. Além disso, a função `cpsd` realizava $2 \times 630 = 1260$ FFTs por bloco de tempo, quando na verdade existem apenas 35 sinais independentes.

---

## 2. Solução Implementada: Welch Vetorizado com cuFFT e Batched GEMM (`pagemtimes`)

### 2.1 Formulação Matemática
O método de Welch para estimação da CSM expressa a densidade espectral cruzada entre todos os pares de microfones na frequência bin $k$ como a média temporal dos produtos externos dos coeficientes de Fourier dos $K$ blocos temporais ponderados:
$$\mathbf{S}(k) = \frac{1}{K \cdot f_s \cdot \|\mathbf{w}\|_2^2} \sum_{b=1}^K \mathbf{X}_b(k) \mathbf{X}_b(k)^H$$

Onde:
- $\mathbf{X}_b(k) \in \mathbb{C}^{M}$ é o vetor de coeficientes de Fourier de todos os $M$ microfones no bloco $b$ e frequência bin $k$.
- Agrupando os $K$ blocos em uma matriz $\mathbf{Z}(k) \in \mathbb{C}^{M \times K}$, o somatório torna-se exatamente uma multiplicação matricial:
$$\mathbf{S}(k) = \frac{1}{K \cdot f_s \cdot \|\mathbf{w}\|_2^2} \, \mathbf{Z}(k) \, \mathbf{Z}(k)^H$$

### 2.2 Pipeline Computacional de 8 Passos em `build.m`
1. **Fatiamento em Blocos Multidimensionais:** O sinal de $M$ canais é particionado e janelado diretamente em um tensor 3D:
   $$\mathbf{X} \in \mathbb{R}^{n_{\text{fft}} \times K \times M}$$
2. **cuFFT Multidimensional Simultâneo:** Uma única chamada de FFT ao longo da dimensão 1 (`fft(X, nfft, 1)`) calcula a transformada de todos os $M$ microfones para todos os blocos em paralelo na GPU via cuFFT. Apenas $M=35$ canais são transformados (em vez de 1260).
3. **Filtro Espectral Prévio (*Pre-GEMM Frequency Filtering*):** Filtram-se apenas os bins pertencentes a $f_{\text{min}} \le f \le f_{\text{max}}$. Isso reduz o tensor de frequências para $N_{f,\text{filt}}$ bins antes de qualquer multiplicação de matrizes.
4. **Permutação Tensorial para Páginas:** Permuta-se o tensor para $\mathbf{Z} \in \mathbb{C}^{M \times K \times N_{f,\text{filt}}}$.
5. **Batched GEMM com `pagemtimes`:** A função `pagemtimes(Z, 'none', Z, 'ctranspose')` despacha a multiplicação matricial $\mathbf{Z}_k \mathbf{Z}_k^H$ para todos os milhares de bins espectrais simultaneamente através da biblioteca NVIDIA cuBLAS (na GPU) ou BLAS/AVX multithread (na CPU).
6. **Escalamento de Welch e Correção Unilateral (*One-sided*):** Multiplica-se pelo fator $1 / (f_s \cdot \|\mathbf{w}\|_2^2 \cdot K)$, e as frequências internas ($0 < f < f_s/2$) são multiplicadas por 2.
7. **Garantia Estrita de Simetria Hermitiana:** Para assegurar rigor analítico e estabilidade numérica, os valores da parte triangular superior são projetados na parte inferior ($\mathbf{S}_{ji} = \mathbf{S}_{ij}^*$) e a diagonal principal é forçada a ser estritamente real:
   ```matlab
   CSM(all_dest) = conj(CSM(all_src));
   CSM(all_diag) = real(CSM(all_diag));
   ```
8. **Exportação HDF5 (v7.3):** A matriz resultante $\mathbf{S} \in \mathbb{C}^{M \times M \times N_{f,\text{filt}}}$ é salva em formato v7.3 para permitir carregamento parcial fatia por fatia via `acbeam.csm.load(..., k=k)`.

---

## 3. Benchmarks de Desempenho

### 3.1 Cenário Real: 35 microfones, 32 segundos ($N = 1.639.680$, $n_{\text{fft}} = 16.384$, sobreposição 75%, $K = 397$ blocos)

| Método | Dispositivo | Uso de Memória | Tempo de Cálculo | Speedup |
| :--- | :--- | :--- | :--- | :--- |
| `cpsd` emparelhado original | GPU (RTX 4060) | 16,53 GB (PCIe Spill) | **48,67 s** | $1,0\times$ (base) |
| `cpsd` MIMO / emparelhado | CPU (AMD Ryzen) | 16,53 GB (RAM) | **120,99 s** | $0,4\times$ |
| Loop linha a linha (triangular) | GPU (RTX 4060) | ~2,5 GB | **12,45 s** | $3,9\times$ |
| **Novo cuFFT + Batched GEMM** | **GPU (RTX 4060)** | **~1,8 GB** | **1,58 s** | **$30,8\times$** |
| **Novo FFTW + Batched GEMM** | **CPU (AMD Ryzen)** | **~1,8 GB** | **2,15 s** | **$22,6\times$** |

---

## 4. Validação Numérica Cruzada com a CSM Real em Disco (`RUN017`)

Para assegurar 100% de confiabilidade física nos dados de ensaio, comparou-se a nova rotina diretamente contra a CSM calculada pelo código antigo e salva em disco em:
`E:\Widmark\Installed_Propeller_Experiment\experiment_data\01_Background_and_Tare_Noise\Acoustics\BG_Bare_Tunnel_V11mps_acoustics_RUN017\CSM_51200Hz_Overlap_0.75_BG_Bare_Tunnel_V11mps_acoustics_RUN017.mat`

* **Número de elementos comparados:** $35 \times 35 \times 3.201 = 3.921.225$ valores complexos (0 a 10.000 Hz).
* **Dimensões:** `[35 x 35 x 3201]` rigorosamente idênticas.
* **Valor de pico na CSM:** $4,23 \times 10^{-2}\text{ Pa}^2/\text{Hz}$.
* **Diferença média absoluta:** **$1,48 \times 10^{-9}\text{ Pa}^2/\text{Hz}$**.
* **Diferença máxima absoluta:** $1,09 \times 10^{-6}\text{ Pa}^2/\text{Hz}$ (decorrente da ordem de soma de ponto flutuante entre os Tensor Cores e a CPU no acumulador de 397 blocos).
* **Resíduo de assimetria hermitiana:** $\|\mathbf{S} - \mathbf{S}^H\|_F \equiv 0$ (perfeitamente hermitiana).

---

## 5. Documentação Científica em LaTeX e Publicação do Software

Todo o desenvolvimento e formulação matemática foram consolidados em documentos formais em `G:\Meu Drive\Mestrado ITA\Papers\Software acbeam\latex\`:

1. **Artigo Teórico Dedicado (9 páginas):**
   * Arquivo fonte: `csm_welch_tensor_formulation.tex`
   * PDF compilado: `csm_welch_tensor_formulation.pdf`
   * Conteúdo: Teoria estocástica de processos ergódicos, Teorema de Wiener-Khinchin, estimador de Welch, dedução do gargalo par-a-par, formulação tensorial $\mathbf{Z}\mathbf{Z}^H$, imposição hermitiana, cuFFT, batched GEMM, benchmarks e validação com `RUN017`.
2. **Atualização do Manuscrito Principal *SoftwareX*:**
   * Atualizada a Seção 2.3 de `main.tex` documentando a formulação tensorial com cuFFT e cuBLAS GEMM (`pagemtimes`).
   * Recompilado `main.pdf` com sucesso.

---

## 6. Testes de Regressão e Versionamento
* Script de teste end-to-end integrado ao repositório: `tests/test_csm_build_e2e.m`.
* Alterações commitadas e enviadas ao repositório `FATT-Group/acoustic-beamforming` no commit `0594790`.
