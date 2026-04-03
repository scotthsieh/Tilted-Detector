% extractERF:   Extract the ERF from the source GEANT4 files.
%
% Based on Yuan's loadERF. Reworked per my own liking.
%
% 3.28.2017 change:
% -- added autoshift mechanisms for the charge summing infrastructure
% 
% Scott Hsieh
% 11.16.2015
%
% Yuan's file format:
% Cols are:
% 1-3, x, y, z
% 4, deposited energy
% 5-8 are not used by him

function results = extractERF_scopa(filename,pixelThickness,numPhotons, chargeCloudRadius, pixelSize, param_chargePerKeV)

if nargin == 5
    param_chargePerKeV = 10; % default, charge every 100 eV
end

disp('doing cluster extraction');
data = importdata(filename,'\t');

% flagEve tells us whether or not we've restarted onto a new particle ...
flagEve = double(data(:,1)==-75) .* double(data(:,4)==0);
disp(['Estimated pixel size is ' num2str(2*max(data(flagEve == 1,2)),3)]);
depEng = zeros(numPhotons,1); % energy deposited in a given charge
numP_temp = 1;
AccumulatedERF_Narrow = [];
AccumulatedERF_Expanded = [];
accumulator_ERF = zeros(2,2);
expanded_ERF = zeros(5,5);

shiftXY = doShift(pixelSize);

%pixelSize = 0.3;

for n = 2:length(data)
    
    if (flagEve(n) == 0) % accumulate charge
        totalEnergy_keV= data(n,4)*1e3;
        chargesPer_keV = param_chargePerKeV;
        nCharges = round(totalEnergy_keV * chargesPer_keV);
        
        % conventions for x, y, z are messed up here. photons propagate in
        % "zz" direction. zz does not matter for projection onto pixel.
        % Also, totalEnergy_keV can be negative. I think this only happens
        % during bremstralung events. In this case electron energy goes
        % "backwards" into photon energy, hence explaining the negative
        % sign. In this case we do something of a hack and propagate
        % negative charges.
        
        if (chargeCloudRadius == -1)
            % Taguchi prescribes 15 um radius @ 70 keV
            useCloudRadius = 1/1000 * 15  * (totalEnergy_keV / 70) ^ (1/3);
            [xx, yy, zz] = generateChargeCloud(abs(nCharges), useCloudRadius);
        elseif (chargeCloudRadius == -2)
            % Ira Blevis prescribes r = 50 -> 75 microns for 60 -> 120 keV
            useCloudRadius = 1/1000 * interp1([-99 60 120 9999], [50 50 75 75], totalEnergy_keV);
            [xx, yy, zz] = generateChargeCloud(abs(nCharges), useCloudRadius);
        else
            useCloudRadius = chargeCloudRadius;
            [xx, yy, zz] = generateChargeCloud_Gaussian(abs(nCharges), useCloudRadius);
        end
%        [xx, yy, zz] = generateChargeCloud_Gaussian(abs(nCharges), useCloudRadius);
        xx = xx + data(n,2) + shiftXY(1);
        yy = yy + data(n,3) + shiftXY(2);
        results.impact(n,:) = [shiftXY(1), shiftXY(2)];
        
        % Look for charges in each segment
        for dx = -2:2
            for dy = -2:2
                xxMoved = xx - dx * pixelSize;
                yyMoved = yy - dy * pixelSize;
                nCapturedCharges = sign(nCharges) * sum(  ...
                    (abs(xxMoved) < pixelSize/2) & (abs(yyMoved ) < pixelSize/2 ) ...
                    & (data(n,1) < pixelThickness ) );
                expanded_ERF(dx+3,dy+3) = expanded_ERF(dx+3,dy+3) + 1/chargesPer_keV * nCapturedCharges;
            end
        end
        
%         % disp code
%         plot(xx, yy, '.'); axis(0.2 *[-1 1 -1 1]); grid on;
%         getframe;
%         pause(0.1)
         
        
    else % deposit charge and increment counter
%        AccumulatedERF_Narrow{numP_temp} = accumulator_ERF;
        AccumulatedERF_Expanded{numP_temp} = expanded_ERF;
        accumulator_ERF = accumulator_ERF * 0;
        expanded_ERF = expanded_ERF * 0;
        numP_temp = numP_temp + 1;
        if (numP_temp > numPhotons)
            disp('exiting ERF extraction early');
            break;
        end
        shiftXY = doShift(pixelSize);
    end
end

if(numP_temp~=numPhotons)
    fprintf(['Photon Track is not correct! numP_temp=',num2str(numP_temp),', numP=',num2str(numPhotons),'\n']);
end

results.sourceData = data;
results.erf = AccumulatedERF_Narrow;
results.erfExpanded = AccumulatedERF_Expanded;

end

function shiftXY = doShift(pixelSize)

shiftXY = (rand(2,1) - 0.5) * (pixelSize); % just does it over the active pixel

end

% Random points in a sphere. From:
% http://www.mathworks.com/help/matlab/math/numbers-placed-randomly-within-volume-of-sphere.html
function [xx, yy, zz] = generateChargeCloud(nCharges, cloudRadius)
    rvals = 2*rand(nCharges,1)-1;
    elevation = asin(rvals);
    azimuth = 2*pi*rand(nCharges,1);
    radii = cloudRadius * (rand(nCharges,1).^(1/3));
    [xx,yy,zz] = sph2cart(azimuth,elevation,radii);
end

function [xx, yy, zz] = generateChargeCloud_Gaussian(nCharges, cloudRadius)
    dd = randn(nCharges,3) * cloudRadius;
    xx = dd(:,1);
    yy = dd(:,2);
    zz = dd(:,3);
end