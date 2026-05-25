function weight = coherenceWeighting(CSM_k)
    %COHERENCE_WEIGHT Summary of this function goes here
    %   Detailed explanation goes here
    arguments (Input)
        CSM_k (:, :,:) {mustBeNumeric}
    end
    
    arguments (Output)
        weight {mustBeNumeric}
    end
    M = size(CSM_k, 1);                                                         % number of channels
    Nf = size(CSM_k,3);
    micCoherence = zeros(M, M, Nf, 'like',CSM_k);
    
    [I, J] = ndgrid(1:M, 1:M);
    I = I(:);
    J = J(:);
    
    for k=1:length(I)
        i = I(k);
        j = J(k);
        micCoherence(i,j,:) = abs(CSM_k(i,j,:)).^2./(CSM_k(i, i,:).*CSM_k(j,j,:));
    end
    micCoherence = acbeam.csm.diagRemove(micCoherence);
    weight = sum(micCoherence, 2)/(M-1);
end