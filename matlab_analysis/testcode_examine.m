% Parse a fresh log file and make some plots.

A = dlmread("../mc_sims/log.txt", " ", 1, 0);

%
close all;
figure('Position',[100 100 400 400])
% new entries are [0,0,0,-9]
% after that, it's [x,y,z,E,1]
realHits = (A(:,4) > -9) & (A(:,5) == 2);
nEvents = sum(A(:,4) == -9);

avgEnergyPerPhoton = sum(A(realHits, 4)) ./ nEvents;
keV_sep = 40;
minorHits = realHits & A(:,4) < keV_sep; % small keV deposit
majorHits = realHits & A(:,4) > keV_sep; % small keV deposit
%majorHits = realHits & A(:,5) == 2; % small keV deposit
plot(A(minorHits,1), A(minorHits,2), 'b.', 'MarkerSize', 0.5);
hold on;
plot(A(majorHits,1), A(majorHits,2), 'r+', 'MarkerSize', 3);
hold off;
axis([-1.5 2.5 -1.5 2.5])
title(sum(majorHits))
avgEnergyPerPhoton
%%
histo = [];
accum = 0;
for kk = 1:size(A,1)
    if A(kk,4) == -9
        histo = [histo, accum];
        accum = 0;
    else
        if (A(kk,5) == 2)
            accum = accum + A(kk,4);
        end
    end
end
hist(histo)