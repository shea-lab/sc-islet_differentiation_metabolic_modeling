function [model0] = default_bounds_nickles_iHuman_clean(model0)
%% Setting exchange rxn bounds based on Nickle's model

% STEP 1: Close all exchanges by default
[exRxns, ~] = getExchangeRxns(model0);
model0 = changeRxnBounds(model0, exRxns, 0, 'l');      % No uptake by default
model0 = changeRxnBounds(model0, exRxns, 1000, 'u');   % Allow secretion

% Modify iHuman bounds to match RECON1 bounds
model0 = changeRxnBounds(model0,'MAR09061',-0.5,'l'); %Alanine, normally -0.05
model0 = changeRxnBounds(model0,'MAR09067',-0.05,'l'); %Glycine
model0 = changeRxnBounds(model0,'MAR09062',-0.05,'l'); %Asaparagine
model0 = changeRxnBounds(model0,'MAR09071',-0.05,'l'); %GLutamate
model0 = changeRxnBounds(model0,'MAR09063',-0.5,'l'); %GLutamine
model0 = changeRxnBounds(model0,'MAR09070',-0.05,'l'); %Aspartate
model0 = changeRxnBounds(model0,'MAR09068',-0.5,'l'); %Proline, normally -0.05
model0 = changeRxnBounds(model0,'MAR09069',-0.05,'l'); %Serine

model0 = changeRxnBounds(model0,'MAR09066',-0.05,'l'); %Arginine
model0 = changeRxnBounds(model0,'MAR09065',-0.05,'l'); %Cysteine
model0 = changeRxnBounds(model0,'MAR09038',-0.05,'l'); %Histidine
model0 = changeRxnBounds(model0,'MAR09039',-0.05,'l'); %Isoleucine
model0 = changeRxnBounds(model0,'MAR09040',-0.05,'l'); %Leucine
model0 = changeRxnBounds(model0,'MAR09041',-0.05,'l'); %Lysine
model0 = changeRxnBounds(model0,'MAR09042',-0.05,'l'); %Methionine
model0 = changeRxnBounds(model0,'MAR09043',-0.05,'l'); %Phenylalanine
model0 = changeRxnBounds(model0,'MAR09181',-0.05,'l'); %Threonine
model0 = changeRxnBounds(model0,'MAR09217',-0.05,'l'); %Tryptophan
model0 = changeRxnBounds(model0,'MAR09252',-0.05,'l'); %Tyrosine
model0 = changeRxnBounds(model0,'MAR09289',-0.05,'l'); %Valine
model0 = changeRxnBounds(model0,'MAR09109',-0.005,'l'); %Biotin
model0 = changeRxnBounds(model0,'MAR09083',-0.005,'l'); %Choline from choline chloride
model0 = changeRxnBounds(model0,'MAR09150',-1000,'l'); %Chloride from choline chloride
model0 = changeRxnBounds(model0,'MAR09145',-0.005,'l'); %2x pantothenate from calcium pnto
model0 = changeRxnBounds(model0,'MAR09146',-0.005,'l'); %Folate conc based on folinic acid
model0 = changeRxnBounds(model0,'MAR09378',-0.005,'l'); %Nicotinamide/niacinamide
model0 = changeRxnBounds(model0,'MAR09144',-0.005,'l'); %Pyridoxine from pyridoxine hydrochloride
model0 = changeRxnBounds(model0,'MAR09158',-0.005,'l'); %Riboflavin
model0 = changeRxnBounds(model0,'MAR09277',-0.005,'l'); %Thiamin
model0 = changeRxnBounds(model0,'MAR09361',-0.005,'l'); %i-Inisotol/myo-Inisotol

model0 = changeRxnBounds(model0,'MAR09034',-10,'l'); %glucose, normally -5 (Enable this)

model0 = changeRxnBounds(model0,'MAR09048',-10,'l'); % O2, open completely, normally -1
model0 = changeRxnBounds(model0,'MAR09048', 0,'u'); %cell is not generating O2, (Enable this ALWAYS)

% STEP 6: Trace elements and ions (may not matter)
model0 = changeRxnBounds(model0,'MAR09077', -1000, 'l');  % Sodium, normally 0 (Enable this)
model0 = changeRxnBounds(model0,'MAR09150', -1000, 'l');  % Chloride, normally 0 (Enable this)
model0 = changeRxnBounds(model0,'MAR09081', -1000, 'l');  % Potassium, normally 0 (Enable this)
model0 = changeRxnBounds(model0,'MAR09082', -1000, 'l');  % Calcium, normally 0 (Enable this)
model0 = changeRxnBounds(model0,'MAR09072', -1000, 'l');  % Phosphate. normally -1 (Enable this)
model0 = changeRxnBounds(model0,'MAR09076', -1000, 'l');  % Iron (ferrous), normally -1 (Enable this)

%Turn these off for more media accurate simulation
model0 = changeRxnBounds(model0,'MAR09351', -0.05, 'l');      %  GSH, normally 0 (Enable this)
model0 = changeRxnBounds(model0,'MAR09389', -100, 'l');      % protein lysine - normally 0

fprintf('Exchange reactions set using Srirams labs bounds for a clean iHuman!\n');
end