clear all

mydata=load('uzux.txt');
z=mydata(:,1);
x=mydata(:,2);
uz=mydata(:,3);
ux=mydata(:,4);


zz=reshape(z, [241 257]);
xx=reshape(x, [241 257]);
fuz=reshape(uz, [241 257]);
fux=reshape(ux, [241 257]);

figure(1),clf
subplot(221)
imagesc(zz),colorbar
title('Z')
subplot(222)
imagesc(xx),colorbar
title('X')
subplot(223)
imagesc(fuz),colorbar
title('Uz(Z,X)')
subplot(224)
imagesc(fux),colorbar
title('Ux(Z,X)')

figure(2),clf
subplot(121)
surf(xx,zz,fuz); shading interp
view(0,90)
colormap HSV
xlim([0 3200])
ylim([0 3000])
set(gca,'Ydir','reverse')
title('Uz')

subplot(122)
surf(xx,zz,fux); shading interp
view(0,90)
colormap HSV
xlim([0 3200])
ylim([0 3000])
set(gca,'Ydir','reverse')
title('Ux')
