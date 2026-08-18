clear
clc

%%% Input Parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
f = [500:25:1600 1650:50:3200 3300:100:6400 6600:200:12800 13200:400:22000];                   % Frequency of sound emission
c               = 340;                      % Sound speed
k               = 2*pi*(f/c);            % Wave number
Mach            = 0;                        % Mach number.
iter            = 250;                       % Number of iterations for DAMAS.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%% Source position 

% source_pos  = [0,  0, 0.85];  
% 
% [nsource,p]      = size(source_pos);         % Number of sources

r_o             = [ 0,  -0.60,  0.85,   1;
                    0,  -0.45,  0.85,   2;
                    0,  -0.30,  0.85,   3;  % Vector with coordinates of source 1
                    0,  -0.15,  0.85,   4;  % Vector with coordinates of source 2
                    0,  0,      0.85,   5;  % Vector with coordinates of source 2
                    0,  0.15,   0.85,   6;  % Vector with coordinates of source 4
                    0,  0.30,   0.85,   7; % Vector with coordinates of source 5
                    0,  0.45,   0.85,   8;
                    0,  0.60,   0.85,   9];
                
                
                
 r_o_s = r_o([1,3,5,7,9],:); % vector with the chosen sources
       
[nsource,i]      = size(r_o_s);         % Number of sources
                                        
%%%%%%%%%%% Load the array coordinates file %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

eval(['mic_coord =load(''array_high_62mics_meter' '.txt'');'])
nmic            = length(mic_coord);        % Number of microphones
mic_pos         = zeros(nmic,3);            % Initializing mic_pos matrix
for count = 1:nmic                             % Loop over every microphone
    mic_pos(count,1:3) = [mic_coord(count,1) mic_coord(count,2) 0];  % Gives an index to the microphone matrix 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Ap = 4; % Individual source amplitude

%%% select 1 or 2 for either incoherent or coherent sources, respectively
s_ch = 2;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
mic = zeros(1,length(f));


for ii = 1:nmic                              % Loop over every microphone
    
    if s_ch == 1
        mic(nsource,length(f)) = 0;
    elseif s_ch == 2
        mic(1,length(f)) = 0;
    end
    
    for n=1:length(f) % selected frequency range
       
        % Create microphone signals for incoherent sources
        for j = 1:nsource                       
            r_m_k = norm(r_o_s(j,1:3) - mic_pos(ii,1:3));
            if s_ch == 1 %
                mic(j,n) = Ap*(norm(r_o_s(j,1:3))/r_m_k)*exp(-2*pi*1i*f(n)*(r_m_k - norm(r_o_s(j,1:3)))/c);
                
            % Create microphone signals for coherent sources    
            elseif s_ch == 2
                mic(1,n) = mic(1,n) + Ap*(norm(r_o_s(j,1:3))/r_m_k)*exp(-2*pi*1i*f(n)*(r_m_k - norm(r_o_s(j,1:3)))/c);
            end
        end
        
        
    end
    
    str     = ['save mic' num2str(ii) ' mic'];
    eval(str)
    clear mic
    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
CSM = zeros(nmic,nmic,length(f));         % Initializes CSM matrix  

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Create the cross-spectra matrix

for n=1:length(f)
    
    for p = 1:nmic
        eval(['load mic' num2str(p)])
        micp    = mic;
        for q = 1:p
            eval(['load mic' num2str(q)])
            micq    = mic;
            Pxy = 0;
            
            if s_ch == 1
                % Incoherent part
                Pxy  = Pxy +  sum((micp(:,n).').*(micq(:,n)')); % sum(micp(:,n).*conj(micq(:,n))); (.) multiply element by element between two vectors.
                
            elseif s_ch == 2
                % Cohent part
                Pxy = Pxy + micp(1,n)*conj(micq(1,n));
            end
            
            % CSM Assembly
            CSM(q,p,n) = Pxy;
            if (p~=q)
                CSM(p,q,n) = CSM(q,p,n)'; % Cross-spectral matrix simulating uncoherent sources.
            end
            
        end
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%% Microphone mean level - just for checking

 mic_level = zeros(1,length(f));

for qf = 1:length(f)
    
    level = zeros(nmic,1);
    
    for n=1:nmic
        level(n,1) =  abs(CSM(n,n,qf));
    end
    
    mic_level(1,qf) = 10*log10((mean(level(:,1)))/(4*10^(-10)));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

plot(f,mic_level)

mic_level_test_case_11 = mic_level;

save mic_level_test_case_11 mic_level_test_case_11