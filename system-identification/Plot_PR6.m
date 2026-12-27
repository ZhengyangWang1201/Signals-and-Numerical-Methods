% Run after PR6_V2. Figures are also saved beside the script.
folder=fileparts(mfilename('fullpath'));
a=readmatrix(fullfile(folder,'training.csv'),'NumHeaderLines',1);
b=readmatrix(fullfile(folder,'chirp.csv'),'NumHeaderLines',1);
figure('Color','w','Position',[50 50 1080 850]);tiledlayout(3,1)
nexttile;plot(a(:,1),a(:,[2 3]));grid on;legend('Input','Plant');xlim([0 16])
nexttile;plot(a(:,1),a(:,[4 5 6]));grid on;legend('Measured','Median','Low-pass');xlim([8 13])
nexttile;plot(a(:,1),a(:,[3 7 8]));grid on;legend('Plant','FOPDT','LS');xlim([14 21]);xlabel('t, s')
exportgraphics(gcf,fullfile(folder,'responses.png'),'Resolution',150)
figure('Color','w','Position',[50 50 1080 850]);tiledlayout(3,1)
nexttile;plot(b(:,1),b(:,3));grid on;xlim([0 12]);ylabel('Chirp');xlabel('t, s')
nexttile;plot(b(:,1),b(:,4:5));grid on;legend('Plant','LS');xlabel('t, s')
nexttile;plot(b(:,2),b(:,6),'LineWidth',1.5);grid on;xlabel('Frequency, rad/s');ylabel('Sliding NRMSE, %')
exportgraphics(gcf,fullfile(folder,'validation.png'),'Resolution',150)
