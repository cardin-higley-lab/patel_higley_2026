

% Based on Abbott-Regehr Short-Term Synaptic Plasticity Model

function [spkPout,spkNout,spkPxout]=spike2release_v3(spkTimes,baseP, baseN, fDecay, dDecay, loop)

% spkTimes, list of timestamps for action potentials in seconds
% Pr, initial (basal) release probability for a single vesicle
% N, total number of vesicles at the synapse (independently released)
% fDecay, tau for decay of faciliation after previous spikes (sec)
% dDecay, tau for decay of depression after last release (independent for each vesicle)
% loop, number of times to repeat "stim train" and aggregate output

% estimates from in vivo imaging data, awake visual cortex
% layer 2/3:  baseP=0.4, baseN=4, fDecay=0.04, dDecay=0.2
% layer 4:    baseP=1, baseN=4, fDecay=0.04, dDecay=0.2

% outputs:
% spkPout, P(release) for all vesicles at that spike, same for each loop,
%   this depends on spike interval and fDecay
% spkNout, # vesicles released at that spike, #rows = #loops,
%    this depends on P(release) and probabilistic, time-dependent replenishment of vesicles
%    set by dDecay
% spkPxout, overall release probability, product of P(release) and
%    probability of vesicle recovery for that spike

spkPout=zeros(length(spkTimes),loop);

for k=1:loop
    
    spkN=zeros(length(spkTimes),baseN);
    spkPx=zeros(length(spkTimes),baseN);
        
    for i=1:length(spkTimes)
        if(i==1)    % for first spike
            spkPout(i,k)=baseP;
            for v=1:baseN
                spkN(i,v)=coinFlip(spkPout(i,k)); %flip to one if success
                spkPx(i,v)=spkPout(i,k);
            end
        else        % for subsequent spikes
            spkPout(i,k)=baseP;
            for j=1:(i-1) % go through all prior spikes
                spkInterval=spkTimes(i)-spkTimes(j);
                spkPout(i,k)=spkPout(i,k)+((exp(-spkInterval/fDecay)*(1-baseP)));
                if(spkPout(i,k)>1)
                    spkPout(i,k)=1;
                end
            end
    
            for v=1:baseN
                releaseInterval=spkTimes(i)-spkTimes(find(spkN(:,v),1,'last'));
                if(isempty(releaseInterval))  % no prior release events
                    spkN(i,v)=coinFlip(spkPout(i,k));
                    spkPx(i,v)=spkPout(i,k);
                elseif(~isempty(releaseInterval)&coinFlip(1-exp(-releaseInterval/dDecay)))
                    spkN(i,v)=coinFlip(spkPout(i,k));
                    spkPx(i,v)=(1-exp(-releaseInterval/dDecay).*spkPout(i,k));
                end
            end
        end
    end
    
    spkNout(:,k)=sum(spkN,2);    %each row is the total number of vesicles released per stim for one "loop"
    spkPxout(:,k)=mean(spkPx,2);

end
end

