# Detalhes do Debug e Plano de Implementação: Correção da Normalização no CBF

Este documento registra a análise detalhada do bug de escala no Conventional Beamforming (CBF) e o plano aprovado para alinhar as saídas da nova biblioteca `acbeam` com o código legado.

---

## 1. Por que a comparação de vetores de steering não mostrou a diferença?

Durante o início do debug, foi feita uma comparação direta entre o vetor de steering novo ($h_k$) e o legado ($G_k$). Essa comparação resultou em uma equivalência perfeita (razão = 1.0).

**O motivo do "falso positivo":**
No script de validação (`validation.m`), a comparação foi feita da seguinte forma:
```matlab
G_k_norm = G_k ./ sqrt(((abs(G_k))' * (abs(G_k))));
% Comparação: h_k vs G_k_norm
```
Tanto o vetor de steering novo ($h_k$) quanto o vetor legado normalizado ($G_k\_norm$) são normalizados para que sua norma L2 seja **1.0** (dividindo pela raiz da soma dos quadrados dos elementos, $\sqrt{\sum_m |G_m|^2}$).
Como os dois modelos de propagação física (cálculo de distâncias, tempo de chegada e correções de Mach) são idênticos, as formas dos vetores normalizados bateram perfeitamente.

No entanto, a diferença crítica não estava na forma física dos vetores, mas sim na **equação de beamforming** e na forma como o denominador de normalização foi implementado quando a Remoção da Diagonal (`DiagonalRemove = 1`) está ativa:

---

## 2. A Diferença de Normalização no Beamforming

Quando a remoção da diagonal da CSM está ativa (`DiagonalRemove = 1`), a diagonal principal da CSM (as auto-potências dos microfones) é zerada. Para que o nível do mapa CBF de uma fonte pontual não seja alterado pelo descarte desses termos, o denominador do beamforming também deve ser ajustado.

As duas implementações adotaram caminhos diferentes:

1. **Código Legado (USP São Carlos)**:
   Aplica a fórmula:
   $$b_{old}(n, f) = \frac{\mathbf{G}_n \mathbf{CSM}_{zeroed} \mathbf{G}_n^H}{\sum_{m \neq m'} |G_{n, m}| |G_{n, m'}|}$$
   Onde o denominador é a soma dos produtos cruzados das amplitudes do vetor de steering (excluindo a diagonal). 
   Para $M=24$ microfones e amplitudes próximas de 1.0, este denominador vale aproximadamente:
   $$\text{Denominador}_{old} \approx M(M-1) = 24 \times 23 = 552$$

2. **Nova Biblioteca (`acbeam`)**:
   Calcula o beamforming usando os vetores de steering $h$ pré-normalizados na L2 norm (cuja soma de quadrados é 1.0):
   $$b_{new}(n, f) = \mathbf{h}_n^H \mathbf{CSM}_{zeroed} \mathbf{h}_n = \frac{\mathbf{G}_n^H \mathbf{CSM}_{zeroed} \mathbf{G}_n}{\sum_m |G_{n, m}|^2}$$
   Onde o denominador é apenas a soma dos quadrados das amplitudes.
   Para $M=24$ microfones e amplitudes próximas de 1.0, este denominador vale aproximadamente:
   $$\text{Denominador}_{new} \approx M = 24$$

### Consequência:
O mapa gerado pela nova biblioteca dividia por ~24, enquanto o antigo dividia por ~552. Isso causou uma diferença sistemática de:
$$\text{Razão} = \frac{552}{24} \approx 23 \text{ vezes} \quad (\approx 13.6 \text{ dB})$$
Essa diferença não apareceu nos testes do vetor de steering porque eles comparavam os vetores individualmente normalizados a 1.0, omitindo o fato de que a fórmula do beamforming com DR no código legado usava a soma off-diagonal e no novo usava a soma L2 norm.

---

## 3. Comparação de Espectros: O Erro de Validação

Além da diferença de 13.6 dB no mapa bruto devido ao denominador de DR, o teste de espectro original apresentou diferenças de ~31 dB. Descobriu-se que isso ocorreu devido a um erro de comparação cruzada:
- O novo espectro salvo no arquivo de teste foi gerado com `proc.PSFNorm = false` (sem normalização pelo PSF).
- O espectro antigo do arquivo de referência foi gerado com `proc.PSFNorm = true` (normalizado pelo PSF).

A normalização pelo PSF divide a integral do mapa pela integral do PSF, o que introduz um fator de $\sum \text{PSF} \approx 50.5$ ($\approx 17$ dB).
Somando as duas fontes de erro:
$$\text{Diferença Total} = 13.9 \text{ dB (denominador DR)} + 17.0 \text{ dB (falta de norm PSF)} = 30.9 \text{ dB}$$
Isto explica perfeitamente a diferença observada.

---

## 4. Demonstração Matemática da Soma Off-Diagonal

A normalização para o Conventional Beamforming (CBF) com Remoção da Diagonal (Diagonal Removal) exige a divisão pela soma de todos os produtos das amplitudes das funções de transferência entre o ponto de varredura n e os microfones da antena, exceto a diagonal principal:

$$ den = \sum_{i=1}^{M} \sum_{j \neq i}^{M} A_i A_j $$

Podemos simplificar essa soma dupla da seguinte maneira. O quadrado da soma de todas as amplitudes é expandido como:

$$ (\sum_{i=1}^M A_i)^2 = \sum_{i=1}^M \sum_{j=1}^M A_i A_j $$

Dividindo os elementos da dupla somatória entre a diagonal principal (i = j) e fora da diagonal principal (i \neq j):

$$ (\sum_{i=1}^M A_i)^2 = \sum_{i=1}^M A_i^2 + \sum_{i \neq j} A_i A_j $$

Isolando o termo off-diagonal:

$$ \sum_{i \neq j} A_i A_j = (\sum_{i=1}^M A_i)^2 - \sum_{i=1}^M A_i^2 $$

Essa simplificação algébrica exata reduz a complexidade computacional de O(M^2) para O(M), evitando a computação de loops aninhados ou a alocação de matrizes temporárias de produtos cruzados.


---

## 5. Alterações Propostas no Código

Para manter compatibilidade e organizar a arquitetura de maneira otimizada, a normalização será feita diretamente no cálculo do vetor de steering em `+acbeam/+steering/monopole.m`. Isso mantém o algoritmo de beamforming limpo e reduz as divisões redundantes dentro do loop de frequências.

### Alterações em `+acbeam/+steering/monopole.m`

O fator de normalização `norm` (antes restrito à norma L2) passa a computar o denominador de Diagonal Removal caso `cfg.proc.DiagonalRemove` esteja habilitado:

```matlab
    norm = acbeam.utils.to_device(ones(1,Ngrid),cfg);  % [1 x Ngrid]
    if options.normalized
        if isfield(cfg.proc, 'DiagonalRemove') && cfg.proc.DiagonalRemove
            norm = sqrt(sum(A, 1).^2 - sum(A.^2, 1));
        else
            norm = sqrt(sum(A.^2, 1));
        end
    end
```

### Alterações em `+acbeam/+algorithms/cbf.m`

1. Chamar o vetor de steering com `normalized=true` (padrão):
   ```matlab
   H = acbeam.steering.monopole(array, mesh, cfg, normalized=true);
   ```

2. Remover as linhas de cálculo e divisão do denominador `den` e `den_col` de dentro do loop principal em CPU e GPU:
   * **CPU**:
     ```matlab
     b_k = sum(conj(H_k) .* CH, 1).';
     ```
   * **GPU**:
     ```matlab
     b_k = sum(conj(H_k).*CH,1);
     b_k = reshape(b_k, Ny, Nx, []);
     ```
