function dict = process_CdTe_events(energy_keV, max_depth_mm)
% Process the DCS2 mcdict into something that's easier to work with.
% Output is a dictionary of random events with rows of [x, y, nCharges]
% nCharges is set to 100 per keV

mc = load("dcs2_mcdict_32sdev_300_microns.mat");

mc = mc.results{energy_keV};

%%

ctr = 0;
dict = [];
thisEntry = [];
for ii = 1:size(mc.sourceData,1) % doesn't have to be complete
    thisLine = mc.sourceData(ii,:);
    thisLine(4) = round(thisLine(4) * 1000 * 100);
    % format is z | x | y | delta-E | other stuff that we can ignore
    if (thisLine(1) == -75)
        if (ctr > 0)
            dict{ctr} = thisEntry;
        end
        ctr = ctr + 1;
        thisEntry = [];
    elseif (thisLine(1) >= 0 && thisLine(1) <= max_depth_mm)
        thisEntry = [thisEntry; thisLine(2:4)];
    end
end

end