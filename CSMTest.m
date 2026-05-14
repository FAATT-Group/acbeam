%%
clc
clear all
close all
%% Load data
dataPath = fullfile("examples/CSM/");
dataFileName = '9x47_4000rpm.mat'; 
CSMbFileName = "CSM_51200Hz_0_3.125_1600_1603.125_3.125_2000_2003.125_3.125_10000_Hz_Overlap_0.75_9x47_4000rpm.mat"; 
data = load(fullfile(dataPath, dataFileName));
CSMb = load(fullfile(dataPath, CSMbFileName));
CSMb = CSMb.CSM;
dt = data.Signal_00.x_values.increment;
nmics = 24;
%% FFT parameters
nfft = 2^14;
Overlap = 0.75;
noverlap = Overlap*nfft;
win = hanning(nfft);
fs = 1/dt;
df = fs/nfft;

%% Store signals
names = fieldnames(data);

pp = cell(1,length(names));
for i=1:length(names)
    pp{i} = data.(names{i}).y_values.values';
end
pp = gpuArray(cell2mat(pp));
pp_H = pp';
%% Compute CSM
[CSMval, freq] = cpsd(pp, pp, win, noverlap, nfft, fs,'mimo');
pos = find(freq <= 10000);
freq = freq(pos);
CSMval = CSMval(pos, :, :);
CSMval = permute(CSMval, [2 3 1]);%ijk -> kij
CSMval = CSMval.*10^(-0.6);
%% Check
% for i =1:size(CSMval,1)
%     a = squeeze(CSMval(i,:, :));
%     b = CSMval2(:, :, i);
%     cond = all(a(:)==b(:));
%     fprintf('Cond is %s for index %d\n', char(string(cond)), i)
% end
%% Correct CSM data phase
% for i=1:size(CSMval,3)
%     CSMval(:, :, i) = CSMval(:, :, i) + CSMval(:, :, i)' - eye(24).*CSMval(:,:, i);
% end

% CSMval = cell(nmics, nmics);
% for i=1:nmics
%     for j=1:nmics
%         CSMval{i, j} = cpsd(pp(:, i), pp(:, j), win, noverlap, nfft, fs);
%     end
% end
% CSMval = cell2mat(CSMval);
% CSMval = reshape(CSMval, 24, 24,[]);
%% plot
close all
mics = 1:24;
[X, Y] = meshgrid(mics, mics);

i =200;

plotCSMmy = log10(abs(CSMval(:, :, i)));
plotCSM = log10(abs(CSMb(:, :,i)));

plotCSMmy = abs(CSMval(:, :, i));
plotCSM = abs(CSMb(:, :,i));

limits_max = [max(plotCSMmy, [], 'all' ) max(plotCSM, [], "all")];
limits_min = [min(plotCSMmy, [], "all") min(plotCSM, [], "all")];

limits_min = gather(limits_min);
limits_max = gather(limits_max);

figure(Position=[100 100 1500 500])

% subplot(1, 3, 1)
% sgtitle(sprintf('Frequency = %.2f Hz', freq(i)));
semilogy(diag(plotCSMmy))
hold on
semilogy(diag(plotCSM))
hold off
xlabel('mics')
ylabel('Pa^2/Hz')
% contourf(X,Y, plotCSMmy)
% % surf(X, Y, plotCSMmy)
% c1 = colorbar;
% c1.Limits = [min(limits_min) max(limits_max)];
% title('My CSM')
% 
% subplot(1, 3, 2)
% contourf(X,Y, plotCSM)
% % surf(X,Y, plotCSM)
% 
% c2 = colorbar;
% c2.Limits = [min(limits_min) max(limits_max)];
% title('CSM')
% 
% % subplot(1, 3, 3)
% % Plot the difference between the two CSMs
% subplot(1, 3, 3)
% plotDiff = log10(abs(CSMval(:, :, i) -  CSMb(:, :,i)));
% contourf(X,Y, plotCSM)
% % surf(X, Y, plotDiff)
% c3 = colorbar;
% % c3.Limits = [min(plotDiff, [], 'all') max(plotDiff, [], 'all')];
% title('Difference CSM')
