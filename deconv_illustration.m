%% Code to illustrate the effect of optical crosstalk + deconvolution.

storage =[];
for reps = 1:10000
    signal = zeros(15,1);
    
    %signal([3 5 8]+2) = 2;
    %signal([4 6 7]+2) = 1;
    signal([6 7 8]) = [0 1 0];
    
    kernel = 1 * [1 10 100 1000 100 10 1]';
    
    blurred = imfilter(signal, kernel);
    
    nPhotons = poissrnd(blurred);
    
    % approximate deconvolution
    estimated = 1/0.98 * (nPhotons - circshift(nPhotons,1)/10.1 - circshift(nPhotons,-1)/10.1);
    estimated = estimated / 1000;
    storage(reps,:) = estimated;
end

    bar([nPhotons(4:10)/1000], 'FaceAlpha', 0.1)
    hold all;
    bar([estimated(4:10)], 'FaceAlpha', 0.5)
    hold off;
    xlabel('Pixel index'); ylabel('Signal');
    title('impulse response to a single x-ray');
    legend('before correction', 'after correction')
%%
mean(storage(:,5:9))
sqrt(var(storage(:,5:9)))