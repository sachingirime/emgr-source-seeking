clear
clc

% data = importdata("simulation_results.csv",',');
data = readtable('simulation_results.csv');
x0 = [-37,247];
dlim = 5;

emgr = [];
fim = [];
crlb = [];

for i=1:size(data,1)
    
    if strcmp(char(data.Method(i)),'EMGR')
        emgr = [emgr; data.Source_X(i),data.Source_Y(i),...
            data.Total_Time_Taken(i),data.Total_Distance_Travelled(i),data.Distance_to_Source(i)];
    elseif strcmp(char(data.Method(i)),'FIM')
        fim = [fim; data.Source_X(i),data.Source_Y(i),...
            data.Total_Time_Taken(i),data.Total_Distance_Travelled(i),data.Distance_to_Source(i)];
    else
        crlb = [crlb; data.Source_X(i),data.Source_Y(i),...
            data.Total_Time_Taken(i),data.Total_Distance_Travelled(i),data.Distance_to_Source(i)];
    end
end

emgr_dstar = ones(size(emgr,1),1)*x0;
emgr_dstar = sqrt( (emgr_dstar(:,1)-emgr(:,1)).^2 + (emgr_dstar(:,2)-emgr(:,2)).^2 );
fim_dstar = ones(size(fim,1),1)*x0;
fim_dstar = sqrt( (fim_dstar(:,1)-fim(:,1)).^2 + (fim_dstar(:,2)-fim(:,2)).^2 );
crlb_dstar = ones(size(crlb,1),1)*x0;
crlb_dstar = sqrt( (crlb_dstar(:,1)-crlb(:,1)).^2 + (crlb_dstar(:,2)-crlb(:,2)).^2 );

dist_e = [emgr(:,4)./emgr_dstar];
dist_f = [fim(:,4)./fim_dstar];
dist_c = [crlb(:,4)./crlb_dstar];
time_e = [emgr(:,3)];
time_f = [fim(:,3)];
time_c = [crlb(:,3)];
converge_e = [(emgr(:,5)<dlim)];
converge_f = [(fim(:,5)<dlim)];
converge_c = [(crlb(:,5)<dlim)];

mean_dist = [mean(emgr(:,4)./emgr_dstar), mean(fim(:,4)./fim_dstar), mean(crlb(:,4)./crlb_dstar)];
mean_time = [mean(emgr(:,3)),mean(fim(:,3)),mean(crlb(:,3))];
mean_converge = [sum(emgr(:,5)<dlim)/size(emgr,1),sum(fim(:,5)<dlim)/size(fim,1),sum(crlb(:,5)<dlim)/size(crlb,1)];

std_dist = [std(emgr(:,4)./emgr_dstar), std(fim(:,4)./fim_dstar), std(crlb(:,4)./crlb_dstar)];
std_time = [std(emgr(:,3)),std(fim(:,3)),std(crlb(:,3))];
std_converge = [sum( ((emgr(:,5)<dlim)-mean_converge(:,1)).^2)/size(emgr,1),...
    sum( ((fim(:,5)<dlim)-mean_converge(:,2)).^2)/size(fim,1),...
    sum( ((crlb(:,5)<dlim)-mean_converge(:,3)).^2)/size(crlb,1)];

A = [mean_converge;std_converge;mean_dist;std_dist;mean_time;std_time];
csvwrite('results.csv',A);

scatter(log(time_e),dist_e,'r')
hold on
scatter(log(time_f),dist_f,'k')
scatter(log(time_c),dist_c,'b')
hold off
xlabel('log(t)')
ylabel('d/d^*')
saveas(gcf,'distVsTime.png','png')