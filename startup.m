%% BEAMFORMING_LIB — startup
%
% Execute este arquivo UMA VEZ após clonar a biblioteca:
%
%   >> cd C:\libs\beamforming_lib
%   >> startup
%
% O MATLAB lembrará automaticamente do path nas próximas sessões.
% Não é necessário rodar novamente, a menos que reinstale o MATLAB.

root = fileparts(mfilename('fullpath'));
addpath(root);   % adiciona apenas a raiz — o package +beamforming é resolvido automaticamente
savepath;

fprintf('[beamforming_lib] Biblioteca adicionada ao path com sucesso.\n');
fprintf('  Raiz: %s\n', root);
fprintf('  Teste: cfg = acbeam.config.default()\n\n');
