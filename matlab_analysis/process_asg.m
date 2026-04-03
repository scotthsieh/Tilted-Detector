%% Process MTF and produce a basic estimate of DQE(0)

% File names: first is assumed to be 1 mm px, rest are 0.5 mm
fileSet = ["dqe0_conv_1_scan.out", "dqe0_conv_0p5_scan.out", "dqe0_tilt_0p5_scan.out", ...
    "dqe0_tilt_075_scan.out", "dqe0_15xtilt_5_scan.out", "dqe0_20xtilt_5_scan.out"];

caseLabels = ["conventional, 1.0 mm", "conventional, 0.5 mm", "tilted, 0.5 mm", ...
    "1.5x tilt, 0.5 mm", "2.0x tilt, 0.5 mm"];

close all;
figure('Position', [100 100 650 700])
tiledlayout(6,4, "Padding","compact", "TileSpacing","compact");
histoMax = 122.5;

disp(' ')
disp('ASG DQE(0) estimates')
disp('--------------------')
fprintf('None \t1D-ASG\t2D-ASG\t2D-Sparse\n')
for ii = 1:6
    for asgType = 1:4

        % load up the output log
        % skip the first line, which is just a timestamp
        % structure of the log is:
        % X Y Z E S
        % where X Y Z are spatial coordinates of energy deposition
        %       E is the amount of energy deposited, or -9 for a new photon
        %       start (hardcoded magic number)
        %       S is the "type" of deposition: 2 for scintillator, 1 otherwise
        %       specifically, 2 is used for the "scoring volume" defined in GEANT4

        A = dlmread("../mc_sims/output/" + fileSet(ii), " ", 1, 0);

        summaries = [];
        % iterate through the log, build up the aperture
        histo = [];
        accumAny = 0;
        targetLoc = [0 0];
        idx = 1;
        firstLine = true;
        for kk = 1:size(A,1)
            if A(kk,4) == -9
                if (firstLine)
                    % handle the initial condition, otherwise we would dump an
                    % empty event into the first entry of the file
                    firstLine = false;
                    continue;
                end
                summaries(idx,:) = [targetLoc(1:2), accumAny];
                saveEnergy = accumAny;
                idx = idx + 1;
                switch asgType
                    case 1
                        % always accepted
                    case 2 % 1D ASG
                        dx = targetLoc(1) - round(targetLoc(1));
                        if abs(dx) < 0.075
                            saveEnergy = 0;
                        end
                    case 3 % 2D ASG
                        dx = targetLoc(1) - round(targetLoc(1));
                        dy = targetLoc(2) - round(targetLoc(2));
                        if abs(dx) < 0.075 || abs(dy) < 0.075
                            saveEnergy = 0;
                        end
                    case 4 % 2D ASG, sparse
                        dx = targetLoc(1) / 1.5;
                        dy = targetLoc(2) / 3;
                        dx = dx - round(dx);
                        dy = dy - round(dy);
                        % express in terms of fill factors now:
                        if abs(dx) < 0.05 || abs(dy) < 0.025
                            saveEnergy = 0;
                        end
                end

                histo = [histo, saveEnergy];
                accumAny = 0;
                targetLoc = A(kk,1:2);

            else
                if (A(kk,5) == 2) % only for energy dep within scintillator
                    accumAny = accumAny + A(kk,4);
                end
            end
        end

        nexttile;
        histogram(histo, -2.5:5:histoMax, 'Normalization','probability');
        FoM = mean(histo)^2 ./ mean(histo.^2);
        title(['Histogram FoM = ' num2str(FoM*100,3), '%'] )
        if (ii == 3)
            xlabel('energy (keV)');
        end
        fprintf("%2.0f%%\t", 100*FoM);
        axis([-5 120 0 0.4]);
    end
    fprintf("\n", FoM);
end

%% visualize dead events
size(summaries);
active = summaries(:,1) >= -0.5 & summaries(:,1) <= -0.4 ...
        & summaries(:,2) >=0 & summaries(:,2) <= 3;
sum(active)
mean(summaries(active,3))

lowCt = find(summaries(:,3)<3);
plot(summaries(lowCt,1), summaries(lowCt,2), '.');