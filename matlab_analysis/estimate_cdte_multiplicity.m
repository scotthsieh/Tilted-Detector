%% Estimate the multiplicity of a CdTe pixel
% This relies on some outside datasets that are not provided here.

clear all;
close all;
load spectra_120kV_30cm
mcdict = load("dcs2_mcdict_32sdev_300_microns.mat");

%% Details of the external library
% The dictionary was generated in GEANT4 from an older project;
% dictionaries like this were used in Hsieh & Sjolin Med Phys 2018 and for
% many projects after that. Readers interested in building their own tools
% should probably start with PcTK toolkit from Taguchi.

% Briefly, in GEANT4, X-rays of different energies (5 keV steps) were
% incident on CdTe. Energy deposition events are convolved by a Gaussian
% cloud (in this case, 32 microns SD), and total energy within pixel
% boundaries is assumed to be integrated. There is no model of signal
% induction via Shockley-Ramo. 

% The original GEANT4 output could be seen under the sourceData fields,
% although the format is not documented here. Examples of old codes used to
% process this into the erfExpanded field is provided under the ref_codes
% folder. 

%%

spectra = round(spectra);
histoWeighted = zeros(5,1);
LLD = 20; % lowest threshold in keV 
nTotal = 0;

for ee = 30:5:120
    nPhotons = spectra(ee);
    histoE = zeros(5,1);
    for kk = 1:19000
        erf = mcdict.results{ee}.erfExpanded{kk};
        nActive = sum(erf(:) > LLD);
        histoE(nActive+1) = histoE(nActive+1) + 1;
    end
    histoWeighted = histoWeighted + histoE * nPhotons / 19000;
    nTotal = nTotal + nPhotons;
end

histo = histoWeighted / nTotal;
histo = histo(:);
nWt = 0:4;
nWt = nWt(:);
dqe0 = sum(nWt .* histo) ^ 2 / sum(nWt.^2 .* histo);
disp('dqe0, then count | probability')
disp(dqe0);
disp([nWt histo])