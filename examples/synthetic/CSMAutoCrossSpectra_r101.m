%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%% CSM AUTO- AND CROSS- SPECTRA %%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% r1.01 - March, 30th 2018

clear all
close all
clc

% path(path,'..\'); % CSM path

save_data = 1; % 0 = do not save, 1 = save
save_plot = 1; % 0 = do not plot, 1 = save 'png', 2 = save 'pdf', 3 = save 'eps', 4 = save 'fig'
show_title = 0; % 0 = do not save, 1 = save

csm_reduction = 0; % 0 = do not reduce, 1 = reduce

% Microphones employed if CSM reduction
% sensors_set = [1 3 5 7 9 11 13 15 17 19 21 23 25 27 29 31 33 35 37 39 41 43 45 47 49 51 53 55 57 59 61 63 65 67 69 71 73 75 77 79 81 83 85 87 89 91 93 95 97 99 101 103 105 107 109 111]; % 56 microphones
% sensors_set = [1 5 9 13 17 21 25 29 33 37 41 45 49 53 57 61 65 69 73 77 81 85 89 93 97 101 105 109]; % 28 microphones
% sensors_set = [1 9 17 25 33 41 49 57 65 73 81 89 97 105]; % 14 microphones
% sensors_set = [1 17 33 49 65 81 97]; % 7 microphones
% sensors_set = 1:7; % 1st ring
% sensors_set = 1:14; % 1st-2nd ring
% sensors_set = 1:21; % 1st-3rd ring
% sensors_set = 1:28; % 1st-4th ring
% sensors_set = 1:35; % 1st-5th ring
% sensors_set = 1:42; % 1st-6th ring
% sensors_set = 1:49; % 1st-7th ring
% sensors_set = 1:70; % 1st-8th ring
% sensors_set = 1:91; % 1st-9th ring

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Load CSM File %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

load CSM;

%%%%%%%%%%%%%%%%%%%%%%% RESOLUTION / FREQUENCY RANGE %%%%%%%%%%%%%%%%%%%%%%

vf_i = [25 50 100 200 400]; % resolution / steps in frequency
fr_i = [500 1600 3200 6400 12800 18000]; % limits of the frequency range

dm_freq_range_i = [fr_i(1) fr_i(2)+vf_i(2) fr_i(3)+vf_i(3) fr_i(4)+vf_i(4) fr_i(5)+vf_i(5); fr_i(2) fr_i(3) fr_i(4) fr_i(5) fr_i(6)]; % frequency range for beamforming processing
f_i = [dm_freq_range_i(1,1):vf_i(1):dm_freq_range_i(2,1) dm_freq_range_i(1,2):vf_i(2):dm_freq_range_i(2,2) dm_freq_range_i(1,3):vf_i(3):dm_freq_range_i(2,3) dm_freq_range_i(1,4):vf_i(4):dm_freq_range_i(2,4) dm_freq_range_i(1,5):vf_i(5):dm_freq_range_i(2,5)]; % frequencies to be scanned
freq_parameters = [fr_i(1) fr_i(2) vf_i(1); fr_i(2)+vf_i(2) fr_i(3) vf_i(2); fr_i(3)+vf_i(3) fr_i(4) vf_i(3); fr_i(4)+vf_i(4) fr_i(5) vf_i(4); fr_i(5)+vf_i(5) fr_i(6) vf_i(5)]; % frequency parameters


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% CSM reduction %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if csm_reduction == 1 % reduced CSM matrix

    csm_r = zeros(length(sensors_set),length(sensors_set),length(CSM(1,1,1:length(f_i)))); % defining the reduced CSM matrix

    for p1 = 1:length(sensors_set) % setting the reduced CSM matrix
        for p2 = 1:p1
            for p3 = 1:length(CSM(1,1,1:length(f_i)))
                csm_r(p2,p1,p3) = CSM(sensors_set(p2),sensors_set(p1),p3);
                if (p1~=p2)
                    csm_r(p1,p2,p3) = csm_r(p2,p1,p3)';
                end
            end
        end
    end

    clear CSM
    CSM = csm_r;
    clear csm_r

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% CSM AUTO SPECTRUM %%%%%%%%%%%%%%%%%%%%%%%%%%%%

CSMm = zeros(1,length(CSM(1,1,:)));
for i = 1:length(CSM(1,1,:))
    CSM_2D = CSM(:,:,i);
    CSMm(i) = 10*log10(abs(mean(CSM_2D(1:length(CSM(:,1,1))+1:length(CSM(:,1,1))*length(CSM(:,1,1)))))/(4*10^-10)); 
end
clear i
CSM_AS_run0 = CSMm;

if save_data == 1
    save('CSM_AS_run0','CSM_AS_run0');
end

clear CSM_2D;
clear CSMm;


%%%%%%%%%%%%%%%%%%%%%%%%%%%% CSM CROSS SPECTRUM %%%%%%%%%%%%%%%%%%%%%%%%%%%

CSMm = zeros(1,length(CSM(1,1,:)));
for i = 1:length(CSM(1,1,:))
    CSM_2D = CSM(:,:,i);
    CSM_2D(1:length(CSM(:,1,1))+1:length(CSM(:,1,1))*length(CSM(:,1,1))) = 0;
    CSMm(i) = 10*log10(abs(mean(mean(CSM_2D)))/(4*10^-10)); 
end
CSM_CS_run0 = CSMm;

if save_data == 1
    save('CSM_CS_run0','CSM_CS_run0');
end

clear CSM_2D;
clear CSMm;


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Plots %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

h = figure;
semilogx(f_i,CSM_AS_run0,'LineStyle','-','Color',[255 000 000]/255,'LineWidth',3,'MarkerSize',2);
hold on
semilogx(f_i,CSM_CS_run0,'LineStyle','-','Color',[000 000 255]/255,'LineWidth',1.5,'MarkerSize',2);
legend('Auto Spectra','Cross Spectra','Location','SouthWest');
set(legend,'Interpreter','LaTeX','FontSize',20);
if show_title == 1
    title('CSM Auto and Cross Spectra','Interpreter','LaTeX','FontSize',20);
end
xlim([200 20000]);
set(gca,'TickLabelInterpreter','LaTeX','FontSize',20);
xlabel('Frequency [Hz]','interpreter','latex','FontSize',20);
ylabel('PSD [dB/Hz]','Interpreter','LaTeX','FontSize',20);
grid on
hold off
if save_plot == 1
	print('-dpng','CSM_Auto_Cross_run0');
elseif save_plot == 2
	print('-dpdf','CSM_Auto_Cross_run0');
elseif save_plot == 3
    print('-depsc','CSM_Auto_Cross_run0');
elseif save_plot == 4
    savefig(h,'CSM_Auto_Cross_run0','compact');
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%