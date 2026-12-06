function TAU=tau_cal(DEGREE)

temp = DEGREE;
[count bins] = hist(temp,200);
count = count/sum(count);
% figure; loglog(bins, count,'.','LineWidth',0.5);
% hold on
temp_idx = find(count==0);
bins(temp_idx)=[];
count(temp_idx)=[];
p = polyfit(log(bins),log(count),1);
tau = p(1);
% k = exp(p(2));
% x1 = linspace(min(bins), max(bins));
% y1 = k*x1.^tau;
% loglog(x1, y1, 'r')
% hold off
% axis square
% grid on

% xlabel('w'); ylabel('P(w)');  
% legend('data', sprintf('power law fit: P(w) = %.2f * w^{%.2f}', k, tau),...
%     'location', 'southwest')

TAU = tau;

end

