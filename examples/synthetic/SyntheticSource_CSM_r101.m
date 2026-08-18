%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%% COHERENT / INCOHERENT SYNTHETIC SOURCES %%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clearvars
close all
clc

ExperimentalSpectrum = 0; % 0 = do not use, 1 = use

SaveData = 1; % 0 = do not save, 1 = save
SavePlot = 1; % 0 = do not save, 1 = save


%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Input parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%

frequency = [500:25:1600 1650:50:3200 3300:100:6400 6600:200:12800 13200:400:18000]; % Frequency of sound emission
c = 340; % Sound speed
k = 2*pi*(frequency/c); % Wave number
P_ref = 20*10^-6; % Reference pressure, [Pa]
Mach = 0; % Mach number


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Array coordinates %%%%%%%%%%%%%%%%%%%%%%%%%%%%

eval(['MicrophonesCoordinate = load(''array_high_62mics_meter' '.txt'');']); % load microphone array coordinates

NumberOfMicrophones = length(MicrophonesCoordinate); 
MicrophonesPosition = zeros(NumberOfMicrophones,3);
for i = 1:NumberOfMicrophones
    MicrophonesPosition(i,1:3) = [MicrophonesCoordinate(i,1) MicrophonesCoordinate(i,2) 0];
end
clear i


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Sources %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

SelectCoherence = 1; % select 1 or 2 for either incoherent or coherent sources, respectively

z = 0.85; % sources plan, [m]
x = 0.34; % sources horizontal distance referenced to the array center, [m]

NumberOfSources = 10000; % Number of sources

y = -1.3/2:1.3/(NumberOfSources-1):1.3/2; % sources vertical distance referenced to the array center, [m]
for i = 1:NumberOfSources
    r_o_s(i,:) = [x,y(i),z,i]; % source position
end
clear i

% %      x  y      z     n
% r_o = [0, -0.60, z, 1;
%        0, -0.45, z, 2;
%        0, -0.30, z, 3;
%        0, -0.15, z, 4;
%        0, 0,     z, 5;
%        0, 0.15,  z, 6;
%        0, 0.30,  z, 7;
%        0, 0.45,  z, 8;
%        0, 0.60,  z, 9];
%                 
% r_o_s = r_o([1,3,5,7,9],:); % vector with the chosen sources
% 
% NumberOfSources = size(r_o_s); % Number of sources


load ICBF_500_18000Hz_0dB_03_14m_018_08m_0_0m_034_0m_085m_run875; % load experimental data spectrum
PhysicalSource = ICBF_500_18000Hz_0dB_03_14m_018_08m_0_0m_034_0m_085m_run875;
PhysicalSourceAmplitude = P_ref*(10.^(PhysicalSource/20));

SourceAmplitude = zeros(1,length(frequency)); % Individual source amplitude, [Pa]
if ExperimentalSpectrum == 0
    for i = 1:length(frequency)
        SourceAmplitude(i) = 1;
    end
    clear i
elseif ExperimentalSpectrum == 1
    for i = 1:length(frequency)
        SourceAmplitude(i) = PhysicalSourceAmplitude(i);
    end
    clear i
end


%%%%%%%%%%%%%%%%%%%%%%% Microphone data calculation %%%%%%%%%%%%%%%%%%%%%%%

mic = zeros(1,length(frequency));
for id = 1:NumberOfMicrophones
    
    if SelectCoherence == 1 % incoherent sources
        mic(NumberOfSources,length(frequency)) = 0;
    elseif SelectCoherence == 2 % coherent sources
        mic(1,length(frequency)) = 0;
    end
    
    for i = 1:length(frequency)
        for j = 1:NumberOfSources                       
            r_m_k = norm(r_o_s(j,1:3) - MicrophonesPosition(id,1:3));
            if SelectCoherence == 1 % incoherent sources
                mic(j,i) = SourceAmplitude(i)*(norm(r_o_s(j,1:3))/r_m_k)*exp(-2*pi*1i*frequency(i)*(r_m_k - norm(r_o_s(j,1:3)))/c);
            elseif SelectCoherence == 2 % coherent sources
                mic(1,i) = mic(1,i) + SourceAmplitude(i)*(norm(r_o_s(j,1:3))/r_m_k)*exp(-2*pi*1i*frequency(i)*(r_m_k - norm(r_o_s(j,1:3)))/c);
            end
        end
        clear j
    end
    clear i
    
    ArrayData(:,:,id) = mic;
    
    clear mic
    
end
clear id


%%%%%%%%%%%%%%%%%%%%%%%%%%%%% CSM calculation %%%%%%%%%%%%%%%%%%%%%%%%%%%%%

CSM = zeros(NumberOfMicrophones,NumberOfMicrophones,length(frequency));
for i = 1:length(frequency)
    
    for p = 1:NumberOfMicrophones
        micp = ArrayData(:,:,p);
        for q = 1:p
            micq = ArrayData(:,:,q);
            Pxy = 0;
            
            if SelectCoherence == 1 % Incoherent part                
                Pxy  = Pxy +  sum((micp(:,i).').*(micq(:,i)')); % sum(micp(:,n).*conj(micq(:,n))); (.) multiply element by element between two vectors.                
            elseif SelectCoherence == 2 % Cohent part                
                Pxy = Pxy + micp(1,i)*conj(micq(1,i));
            end            
            
            CSM(q,p,i) = Pxy; % CSM Assembly
            if (p ~= q)
                CSM(p,q,i) = CSM(q,p,i)';
            end
            
        end
        clear q
    end
    clear p
end

if SaveData == 1
    save CSM CSM
end


%%%%%%%%%%%%%%%%%%%%%%%%%% Microphone mean level %%%%%%%%%%%%%%%%%%%%%%%%%%

ReferenceMicrophoneLevel = zeros(1,length(frequency));
for i = 1:length(frequency)    
    level = zeros(NumberOfMicrophones,1);    
    for m = 1:NumberOfMicrophones
        level(m,1) =  abs(CSM(m,m,i));
    end
    clear m
    ReferenceMicrophoneLevel(1,i) = 10*log10((mean(level(:,1)))/(P_ref^2));
end
clear i

if SaveData == 1
    save ReferenceMicrophoneLevel ReferenceMicrophoneLevel
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

h = figure;
semilogx(frequency,ReferenceMicrophoneLevel,'-','LineWidth',2);
hold on
xlim([400 20000]);
% xlim([0 150]);
set(get(gca,'YLabel'),'String','PSD [dB/Hz]','Interpreter','Latex','FontSize',20);
set(get(gca,'XLabel'),'String','Frequency [Hz]','Interpreter','Latex','FontSize',20);
set(gca,'TickLabelInterpreter','Latex','FontSize',20);
grid on
if SavePlot == 1
    NamePlot = strcat('ReferenceMicrophoneLevel');
    print('-dpng',NamePlot,h);
end

    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%