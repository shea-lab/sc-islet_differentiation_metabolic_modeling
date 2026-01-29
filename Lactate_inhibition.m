%% RUN THIS SCRIPT AFTER RUNNING THE MAIN SCRIPT
model_L = model0;
model_L = changeRxnBounds(model_L,'LDH_L',0,'b'); %block lactate dehydrogenase
model_L = changeRxnBounds(model_L,'LDH_Lm',0,'b'); %block lactate dehydrogenase

%S6 LDH blocked
[fluxr16l, growthr16l, objectiver16l, inconsistencies6l, modelpost] = constrain_flux_regulation_inconsistencies_V2(model_L,... 
    onreactionsS6_r, offreactionsS6_r, u_kappa, u_rho, [],[],[], minfluxflag); %This one works now, seems like the softer constraints for off is better

%% Create table of all reactions with flux rates per stage
fluxtab6l = table(fluxr16a, fluxr16l, fluxr1hi); %this is LDH_L comparison
fluxtab6l.Properties.VariableNames = ["S6","S6 LDHi","HI"];

fluxtab6l_array = table2array(fluxtab6l);

active_reactions6l = any(fluxtab6l_array ~= 0, 2);
fluxtab6l_filtered = fluxtab6l(active_reactions6l, :);
fprintf('Reactions filtered from fluxtab6l: %d out of %d\n', sum(~active_reactions6l), height(fluxtab6l));

%Just human and 6 all, LDHi - USE FILTERED DATA
fluxtab6l_2 = table2array(fluxtab6l_filtered)';
[fluxcoeff6l, fluxscores6l, ~, ~, explained6l] = pca(fluxtab6l_2);
comp1scores6l = fluxscores6l(:,1);
comp2scores6l = fluxscores6l(:,2);

colors = [
    0 0 1         % S6 - blue
    0 1 0         % S6 LDHi - green
    0 0 0         % HI - black
    ];

figure(2)
hold on
labels = {'S6','S6 LDHi','HI'};
x = comp1scores6l;
y = comp2scores6l;

h = gobjects(numel(x),1); % create empty handle array
for i = 1:numel(x)
    h(i) = scatter(x(i), y(i), 100, colors(i,:), 'filled');
end
legend(h, labels)
title('PCA - Active Reactions Only')
xlabel('PC1')
ylabel('PC2')
hold off