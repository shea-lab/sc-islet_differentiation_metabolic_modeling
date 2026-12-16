function [model0] = default_bounds_nickles_iHuman(model0)
%% Setting exchange rxn bounds based on Nickle's model

% We don't need to close all Exchange Rxns, since they're closed by default
% in the modified iHuman model I got from Nickles. There are a few that are
% different, and they're taken care of here. Best results come from leaving
% everything default, except for O2 secretion and trace elements

% So far what gives the best results is what is shown below, indicated by
% "Enable this" (or uncommenting it). Unbounding oxygen leads to some
% insane results

% STEP 1: Close all exchanges by default
%exRxns = model0.rxns(startsWith(model0.rxns, 'EX_'));
%model0 = changeRxnBounds(model0, exRxns, 0, 'l');      % No uptake by default
%model0 = changeRxnBounds(model0, exRxns, 1000, 'u');   % Allow secretion

% Modify iHuman bounds to match RECON1 bounds
model0 = changeRxnBounds(model0,'MAR09034',-10,'l'); %glucose, normally -5 (Enable this)
model0 = changeRxnBounds(model0,'MAR09047',0,'l'); %H2O, normally open to -1 (Enable this)

%model0 = changeRxnBounds(model0,'MAR09048',-1000,'l'); % O2, open completely, normally -1
model0 = changeRxnBounds(model0,'MAR09048', 0,'u'); %cell is not generating O2, (Enable this ALWAYS)

model0 = changeRxnBounds(model0,'MAR09074', 0, 'l'); % Sulfate, normally -1 (Enable this)

%model0 = changeRxnBounds(model0,'MAR09061',-0.5,'l'); %Alanine, normally -0.05
%model0 = changeRxnBounds(model0,'MAR09068',-0.5,'l'); %Proline, normally -0.05

% STEP 4: MCDB131 componenents not in NEAAs
%model0 = changeRxnBounds(model0,'MAR09159',-0.005,'l'); %Thiamine, normally -0.05


% STEP 6: Trace elements and ions (may not matter)
model0 = changeRxnBounds(model0,'MAR09077', -1000, 'l');  % Sodium, normally 0 (Enable this)
model0 = changeRxnBounds(model0,'MAR09150', -1000, 'l');  % Chloride, normally 0 (Enable this)
model0 = changeRxnBounds(model0,'MAR09081', -1000, 'l');  % Potassium, normally 0 (Enable this)
model0 = changeRxnBounds(model0,'MAR09082', -1000, 'l');  % Calcium, normally 0 (Enable this)
model0 = changeRxnBounds(model0,'MAR09072', -1000, 'l');  % Phosphate. normally -1 (Enable this)
model0 = changeRxnBounds(model0,'MAR09076', -1000, 'l');  % Iron (ferrous), normally -1 (Enable this)

%Turn off exchanges not open in RECON1. May reopen this if weird things
%happen
model0 = changeRxnBounds(model0,'MAR09151', 0, 'l');   % alpha-tocopherol, normally -0.005 (Enable this)
model0 = changeRxnBounds(model0,'MAR09153', 0, 'l');   % gamma-tocopherol, normally -0.005 (Enable this)
model0 = changeRxnBounds(model0,'MAR09167', 0, 'l');   % lipoic acid, normally -0.005 (Enable this)
model0 = changeRxnBounds(model0,'MAR09269', 0, 'l');   % aquacob(III)alamin, normally -0.005 (Enable this)
model0 = changeRxnBounds(model0,'MAR09358', 0, 'l');   % hypoxanthine, normally -0.05 (Enable this)
model0 = changeRxnBounds(model0,'MAR09404', 0, 'l');   % retinoate, normally -0.005 (Enable this)
model0 = changeRxnBounds(model0,'MAR09423', 0, 'l');   % thymidine, normally -0.05 (Enable this)

%Turn these off for more media accurate simulation
model0 = changeRxnBounds(model0,'MAR09351', -0.05, 'l');      %  GSH, normally 0 (Enable this)
%model0 = changeRxnBounds(model0,'MAR09389', -100, 'l');      % protein lysine - normally 0

fprintf('Exchange reactions set using Srirams labs bounds for iHuman!\n');
end