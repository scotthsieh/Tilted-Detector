% stupid model

img = zeros(200,200);

layer = img * 0;
for xx = 1:4:200
    for yy = 1:4:200
        layer(xx,:) = 1;
        layer(:,yy) = 1;
    end
end
l1 = layer;
img = img + layer;

tada = 1:4:200;
%for itr = 1:2:numel(tada)
%    tada(itr) = tada(itr)+1; 
%    tada(itr+1) = tada(itr+1)-1; 
%end
tada = tada + 1;

layer = layer * 0;
for xx = tada
    for yy = tada
        layer(xx,:) = 1;
        layer(:,yy) = 1;
    end
end
img = img + layer;
close all;
l2 = layer;
imshow(imresize(img, 5, 'nearest'), [])

%%
%imshow(imresize(img, 5, 'nearest'), [])

rgb = [];
rgb(:,:,1) = l1;
rgb(:,:,2) = l2*0.5 + l1*0.5;
rgb(:,:,3) = l2;

imshow(imresize(rgb(1:50,1:50,:), 10, 'nearest'), [])

