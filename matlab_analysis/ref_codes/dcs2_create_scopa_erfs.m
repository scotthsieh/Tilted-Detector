%% So let's just build an ERF and see what happens?

for pixelSize = 0.2:0.1:0.4
    chargeCloud = 32; % in microns
    nEvents = 19990;
    pathBase = 'C:\Users\shsieh\Documents\Data\CZT Summing\Session 1b\';
    keV_Set = 30:5:145;
    results = [];
    for keV = keV_Set % or 100
        fname = [pathBase 'photonTraj_' int2str(keV) '.txt']
        results{keV} = extractERF_scopa(fname, ...
            1.6, ... % mm deep CdTe
            nEvents, ... % number events to process
            chargeCloud / 1000, ...
            pixelSize, ...
            100 ); % radius of charge cloud
        % Bin them into ERFs
    end

    scopa_info = [];
    scopa_info.pixelSize = pixelSize;
    scopa_info.gaussianChargeCloudRadius = chargeCloud;

    save(['dcs2_mcdict_' int2str(chargeCloud) 'sdev_' int2str(pixelSize * 1000) '_microns'], 'results', 'scopa_info');
end

%% Verification test code
rt = 0;
dbl = 0;
ee = 50;
%results = results_small;
ta = [];
for kk = 1:10000
    tmp = sum(results{ee}.erfExpanded{kk}(:) > 25);
    %ta(kk) = sum(results{ee}.erfExpanded{kk}(:)) + randn(1)*5;
    ta(kk) = results{ee}.erfExpanded{kk}(3,3) + randn(1)*3;
    if (tmp == 1)
        rt = rt + 1;
    end
    if (tmp > 1)
        dbl = dbl + 1;
    end
end
disp('--')
disp(rt / 10000)
disp(dbl / 10000)

hist(ta, 40);

%% ADDED 5/8/19 -- also do this for small pixels! Nothing else is changed here.

for pixelSize = 0.1
    chargeCloud = 32; % in microns
    nEvents = 19990;
    pathBase = 'C:\Users\shsieh\Documents\Data\CZT Summing\Session 1b\';
    keV_Set = 30:5:145;
    results = [];
    for keV = keV_Set % or 100
        fname = [pathBase 'photonTraj_' int2str(keV) '.txt']
        results{keV} = extractERF_scopa(fname, ...
            1.6, ... % mm deep CdTe
            nEvents, ... % number events to process
            chargeCloud / 1000, ...
            pixelSize, ...
            100 ); % radius of charge cloud
        % Bin them into ERFs
    end

    scopa_info = [];
    scopa_info.pixelSize = pixelSize;
    scopa_info.gaussianChargeCloudRadius = chargeCloud;

    save(['dcs2_mcdict_' int2str(chargeCloud) 'sdev_' int2str(pixelSize * 1000) '_microns'], 'results', 'scopa_info');
end
