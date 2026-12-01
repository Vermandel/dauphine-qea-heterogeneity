function fig = plot_intertemporal_mpcs(impc)
% Optional plot of spending out of a one-off euro of cash. No solve or file write.
fig = figure('Color','w');
bar(impc.quarter,impc.cash_now);
hold on;
plot(impc.quarter,impc.cum_now,'-o');
xlabel('Quarters since receipt');
ylabel('Cents per euro received');
title('Spending out of one euro received today');
legend('This quarter','Spent to date','Location','best');
grid on;
end
