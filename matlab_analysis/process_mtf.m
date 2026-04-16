%% Process MTF and produce a basic estimate of DQE(0)

%fileSet = ["conv_1_scan.out", "conv_0p5_scan.out", "tilt_0p5_scan.out"];

DO_OVERTILT = false;

% how much crosstalk for Cartesian neighbors spills in?
CROSSTALK_LEVEL = 0.1; 

if (DO_OVERTILT)
    fileSuffix = ["conv_1_scan.out", "conv_0p5_scan.out", "tilt_0p5_scan.out", "tilt_75_scan.out", "tilt15x_scan.out", "tilt20x_scan.out", "CdTe"];
    prefixList = ["60keV_", "120keV_"];
    caseLabels = ["conventional, 1.0 mm", "conventional, 0.5 mm", ...
        "tilted, 0.5 mm", "tilted, 0.5 mm", "1.5x tilt, 0.5 mm", "2.0x tilt, 0.5 mm", ...
        "CdTe, 0.3 mm"];
else
    fileSuffix = ["conv_1_scan.out", "conv_0p5_scan.out", "tilt_0p5_scan.out"];
    prefixList = ["60keV_", "120keV_"];
    caseLabels = ["conventional, 1.0 mm", "conventional, 0.5 mm", "tilted, 0.5 mm"];
end

%fileSet = ["50keV_conv_1_scan.out", "50keV_conv_0p5_scan.out", "50keV_tilt_0p5_scan.out"];
%histoMax = 102.5;
histoMax = 122.5;

close all;
layoutTitles = ["Resolution and Dose Efficiency at 60 keV", "Resolution and Dose Efficiency at 120 keV"];

mtfSets = [];
apertureSets = [];
%for filePrefix = ["50keV_", "60keV_", "120keV_"]
masterLoop = 1;
for filePrefix = prefixList
    fileSet = filePrefix + fileSuffix;
    figure('Position', [100 100 650 700])
    TL = tiledlayout(numel(fileSuffix),3, "Padding","tight", "TileSpacing","tight");
    plotIt = 1:numel(fileSuffix);
    for ii = 1:numel(fileSuffix)
        % hardcoded geometry definitions
        if (ii == 1) % 1 mm pixel
            pxSize = 1;
            drawLines = 2*[50 100];
            truncFig = 0;
        elseif (ii == 4)
            % 0.75 mm pixel
            pxSize = 0.75;
            % not meant to draw a fig for this one
            drawLines = 2*[25 50 75 100];
            truncFig = 0;
        else
            % 0.5 mm pixel
            pxSize = 0.5;
            drawLines = 2*[25 50 75 100];
            truncFig = 250;
        end

        if (fileSuffix(ii) == "CdTe")
            pxSize = 0.3;
            drawLines = 2*[50 65];
            truncFig = 200;
            % alternate pathway for CdTe?
            % irradiate a 3 mm by 3 mm region, step size of 50 microns
            % goes from -0.975:1.975 in 50 micron steps * 60 steps by convention
            % repeat with 100 X-rays per location 
            % count nHits when at least 20 keV (2,000) charges are in pixel
            if (filePrefix == "60keV_")
                dd = process_CdTe_events(60, 1.6);
            elseif (filePrefix == "120keV_")
                dd = process_CdTe_events(120, 1.6);
            else
                error("wrong settings");
            end
            n_steps = 60;
            aperture = zeros(n_steps, n_steps);

            % construct a 60x60 aperture function, stepped at 50 microns.
            % for each point, sample N_REP events, and calc the probability
            % of getting at least 20 keV in the pixel with a SD of 32
            % microns.

            N_CDTE_REP = 10;
            CDTE_MM = 0.3; 
            histo = []; % not used in this loop
            % mm spacing, designed to do centering
            stepSpace = -1.475 + 60/1000 * (0:59);
            for xIdx = 1:n_steps
                for yIdx = 1:n_steps
                    randIdx = randi(19000, [1, N_CDTE_REP]);
                    nCts = 0;
                    % get a list of charges, each 0.1 keV
                    for rr = randIdx
                        chargeLocSet = [];
                        eventList = dd{rr};
                        for ee = 1:size(eventList, 1)
                            xxCharge = stepSpace(xIdx) + eventList(ee,1);
                            yyCharge = stepSpace(yIdx) + eventList(ee,2);
                            chargeLocSet = [chargeLocSet; repmat([xxCharge, yyCharge], [eventList(ee,3), 1])];
                        end
                        % perturb and count
                        if numel(chargeLocSet) == 0
                            continue;
                            histo = [histo, 0];
                        end
                        chargeLocSet = chargeLocSet + randn(size(chargeLocSet)) * 0.032; % SD size
                        nSurvive = sum( (chargeLocSet(:,1) >= 0) .* (chargeLocSet(:,1) <= CDTE_MM) .* ...
                             (chargeLocSet(:,2) >= 0) .* (chargeLocSet(:,2) <= CDTE_MM));
                        if (nSurvive > 200) % 20 keV
                            nCts = nCts + 1;
                        end
                        histo = [histo, size(chargeLocSet,1)/10];
                    end
                    aperture(xIdx, yIdx) = nCts / N_CDTE_REP;
                    
                end
            end
            
        else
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
    
            % define the internal grid used for the Monte Carlo raster scan
            n_steps = 60;
            aperture = zeros(n_steps, n_steps);
    
            % iterate through the log, build up the aperture
            histo = [];
            accumCenter = 0;
            accumAny = 0;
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
                    histo = [histo, accumAny];
                    aperture(idx) = aperture(idx) + accumCenter;
                    accumCenter = 0;
                    accumAny = 0;
                    idx = idx + 1;
                    if (idx > n_steps^2)
                        % reset the raster scan loop
                        idx = 1;
                    end
                else
                    if (A(kk,5) == 2) % only for energy dep within scintillator
                        accumAny = accumAny + A(kk,4);
                        xx = A(kk,1);
                        yy = A(kk,2);
    
                        if ( xx >= 0 && xx <= pxSize && yy >= 0 && yy <= pxSize)
                            accumCenter = accumCenter + A(kk,4);
                        elseif ( xx >= -pxSize && xx <= 2*pxSize && yy >= 0 && yy <= pxSize)
                            accumCenter = accumCenter + A(kk,4) * CROSSTALK_LEVEL;
                        elseif ( xx >= 0 && xx <= pxSize && yy >= -pxSize && yy <= 2*pxSize)
                            accumCenter = accumCenter + A(kk,4) * CROSSTALK_LEVEL;
                        end
                    end
                end
            end
        end

        % make figures
        apertureSets{masterLoop, ii} = aperture;
        ups = imresize(aperture, 5, 'nearest');
        ups(drawLines,:) = max(aperture(:));
        ups(:,drawLines) = max(aperture(:));
        if (truncFig > 0)
            ups = ups(1:truncFig,1:truncFig);
        end

        nexttile;
        imshow(ups, [ ], 'border', 'tight');
        if (ii == 1)
            title('aperture', 'FontSize', 15);
        end

        label_h = ylabel(caseLabels(ii), 'FontSize', 15, 'FontWeight','bold');
        label_h.Position(1) = label_h.Position(1) + 30;

        nexttile;
        bigAperture = zeros(600,600);
        bigAperture(1:60,1:60) = aperture;
        mtfRaw = abs(fft2(bigAperture));
        mtfSets{masterLoop, ii} = mtfRaw;
        mtfZoom = mtfRaw([1:100 end-98:end], [1:100 end-98:end]);
        %mtfZoom = mtfRaw;
        imshow(imresize(fftshift(mtfZoom), 10, 'nearest'), []);
        if (ii == 1)
            title('2D MTF, zoomed', 'FontSize', 15);
        end

        nexttile;

        histogram(histo, -2.5:5:histoMax, 'Normalization','probability');
        FoM = mean(histo)^2 ./ mean(histo.^2);
        title(['Histogram FoM = ' num2str(FoM*100,3), '%'] )
        if (ii == 3)
            xlabel('energy (keV)');
        end
        if (ii == 1 && filePrefix == "60keV_")
            text(35, 0.1, 'K-escape', 'HorizontalAlignment', 'center', 'FontSize', 12);
            text(-3, 0.22, 'punch-thru', 'FontSize', 12);
            text(80, 0.67, 'photopeak', 'HorizontalAlignment', 'right', 'FontSize', 12);
        end
        if (ii == 1 && filePrefix == "120keV_")
            text(38, 0.1, 'Compton', 'HorizontalAlignment', 'center', 'FontSize', 12);
            text(38, 0.05, '(rare)', 'HorizontalAlignment', 'center', 'FontSize', 12);
        end
    end
    title(TL, layoutTitles(masterLoop), 'FontSize', 20, 'FontWeight', 'bold')
    masterLoop = masterLoop + 1;
    savefig("figures/mtf_" + filePrefix + "run")
end

%% Make MTF figure
% This implemenets a radially averaged MTF calculation

if (DO_OVERTILT == false)
    error('code currently only runs with overtilt');
end
for mm = 1:2
    close all;
    figure('Position', [100 100 400 300])

    colorSet = orderedcolors("gem");
    fprintf('MTF TABLE: 10%% cutoffs\nradial\tx-MTF\tdiag-1\tdiag-2\n')
    for ll = 1:7
        % radial average MTF
        figure(1);
        gridThis = mtfSets{mm,ll};
        
        % we have 50 micron sampling in the grid, so
        % FT units go from 0 freq to (50 micron)^-1 = 200 cm^-1, 
        % but we also have wraparound
        
        N = 600;
        Fs = 200; % lp/cm
        freq = Fs/N*[(0:N/2) -1*((N/2-1):-1:1)];
        [fX, fY] = meshgrid(freq, freq);
        phaseTheta = atan2d(fY, fX);
        phaseTheta(phaseTheta < 0) = phaseTheta(phaseTheta < 0) + 360;

        fR = sqrt(fX.^2 + fY.^2);

        % exclude stuff outside of range
        %fR(phaseTheta < thetaRange(1)) = max(fR(:));
        %fR(phaseTheta > thetaRange(2)) = max(fR(:));

        for mtfType = [1:4]
            % choose how frequently we want to sample in our gridding

            if (mtfType == 1) % radial average
                freqSampleRate = 0.5;
                nearData = accumarray(round(fR(:) / freqSampleRate)+1,gridThis(:));
                near0 = accumarray(round(fR(:) / freqSampleRate)+1,gridThis(:) .^ 0);
                ff = (0:9999)*freqSampleRate;
                ff = ff(1:numel(near0));
                
                radialAvgMTF = nearData ./ (near0+eps);
                radialAvgMTF = radialAvgMTF ./ radialAvgMTF(1);

                foundMTF = radialAvgMTF;
                foundF = ff;
            elseif (mtfType == 2)
                xMTF = gridThis(1,:);
                xMTF = xMTF ./ xMTF(1);
                foundMTF = xMTF;
                foundF = fR(1,:);
                % x-direction
            elseif (mtfType == 3)
                diagMTF = [];
                diagF = [];
                for ptLoc = 1:300
                    diagMTF(ptLoc) = gridThis(ptLoc,ptLoc);
                    diagF(ptLoc) = fR(ptLoc, ptLoc);
                end
                diagMTF = diagMTF ./ diagMTF(1);
                foundMTF = diagMTF;
                foundF = diagF;
                % x-direction
                fyi_check1 = [foundF; foundMTF];
            elseif (mtfType == 4)
                diagMTF = gridThis(1,1);
                diagF = fR(1,1);
                for ptLoc = 2:300
                    diagMTF(ptLoc) = gridThis(ptLoc, 602-ptLoc);
                    diagF(ptLoc) = fR(ptLoc, 602-ptLoc);
                end
                diagMTF = diagMTF ./ diagMTF(1);
                foundMTF = diagMTF;
                foundF = diagF;
                fyi_check2 = [foundF; foundMTF];
            else
                error('wrong mtf');
            end
            lType = ["-", "-.", "-.", "-."];
            lw = [1.75, 1,1,1];
            if (ll <= 4 || ll == 7)
                plot(foundF, foundMTF, lType{mtfType}, 'LineWidth', lw(mtfType), 'Color', colorSet(ll,:));
                hold all;
            end
            axis([0 35 0 1]);
            xlabel('frequency (lp/cm)');
            ylabel('modulation transfer function')

            ups_yy = interp(foundMTF, 10);
            ups_xx = interp(foundF, 10);
    
            cutoff10 = find(ups_yy < 0.1);
            cutoff10 = cutoff10(1);
%            fprintf('-- For mode %i & mtf %i, 10%% cutoff is at %2.1f lp/cm \n', ll, mtfType, ...
%                foundF(cutoff20));
            fprintf('%2.1f\t', ups_xx(cutoff10));
            
            title('MTFs at 120 keV') % 60 keV is overwritten
        end
        fprintf('\n');
        
        % check: the 'natural' resolution for 1 mm pixel should be 5 lp/cm, and
        % we should reach zero MTF for a sawtooth or sinusoid at 10 lp/cm (as each
        % pixel integrates over a whole period). but in reality, with reflective
        % septa, our detectors get pushed slightly to the right, so this happens at
        % 11 lp/cm

    end
    hold off;
end
disp('[done]')
%legend('conventional, 1.0 mm px', 'conventional, 0.5 mm px', ...
%    'tilted, 0.5 mm px', 'tilted, 0.75 mm px', '1.5x tilt, 0.5 mm px', '2.0x tilt, 0.5 px');

legend('conventional 1.0 mm px, radial avg', 'single direction', '', '', ...
    'conventional 0.5 mm px, radial avg', 'single direction', '', '', ...
    'tilted, 0.5 mm px', 'single direction', '', '', ...
    'tilted, 0.75 mm px, radial avg', 'single direction', '', '', ...
    'CdTe, 0.3 mm px, radial avg', 'single direction', '', '');

%% just visualize this

lookThis = mtfSets{1 ,ll};

%% descriptive stats on aperture
eeIndex = 1;
disp('=======')
disp([' using energy index ' int2str(eeIndex)])
disp('=======')
n_samples = 100; % normalize to keV, if we know how much was used at each grid point during raster
sum2 = @(caption, x)(fprintf([caption ': %2.2f keV\n'], mean(mean(x/n_samples))));
sum2('central px 1 mm', apertureSets{eeIndex,1}(21:40,21:40))
sum2('corner 1 mm', apertureSets{eeIndex,1}(1:20,1:20))
sum2('side 1 mm', apertureSets{eeIndex,1}(21:40,1:20))
shareFOM = 4*sum(sum(apertureSets{eeIndex,1}(1:40,1:20))) / sum(sum(apertureSets{eeIndex,1}(21:40,21:40)));
disp(['Shared amt: ' int2str(100*shareFOM) '%']);


for ll = 2:3
    disp(['this mode only works for 0.5 mm pitch; analyzing mode = ' int2str(ll)])
    sum2('hi-res central\t', apertureSets{eeIndex,ll}(21:30,21:30))
    sum2('hi-res corner \t', apertureSets{eeIndex,ll}(11:20,11:20))
    sum2('hi-res side   \t', apertureSets{eeIndex,ll}(21:30,11:20))
    sum2('hi-res other-side   \t', apertureSets{eeIndex,ll}(21:30,31:40))
    sum2('hi-res side^2 \t', apertureSets{eeIndex,ll}(21:30,1:10))
    sum2('hi-res knight \t', apertureSets{eeIndex,ll}(11:20,1:10))
    sum2('hi-res corner^2\t', apertureSets{eeIndex,ll}(1:10,1:10))
    sum2('hi-res opp-corner^2\t', apertureSets{eeIndex,ll}(41:50,41:50))
    shareFOM = 4*sum(sum(apertureSets{eeIndex,ll}(11:30,11:20))) / sum(sum(apertureSets{eeIndex,ll}(21:30,21:30)));
    disp(['Shared amt: ' int2str(100*shareFOM) '%']);
end