function [model0] = default_bounds_nickles(model0)
%% Setting exchange rxn bounds based on Nickle's model

% STEP 1: Close all exchanges by default
exRxns = model0.rxns(startsWith(model0.rxns, 'EX_'));
model0 = changeRxnBounds(model0, exRxns, 0, 'l');      % No uptake by default
model0 = changeRxnBounds(model0, exRxns, 1000, 'u');   % Allow secretion

% STEP 2: Open essential inorganics (unlimited) - THESE ARE TURNED OFF IN
% NICKLES MODEL, BUT IT MAKES SENSE TO OPEN THEM
%model0 = changeRxnBounds(model0, 'EX_h2o_e', -1000, 'l');   % Water
%model0 = changeRxnBounds(model0, 'EX_so4_e', -1000, 'l');   % Sulfate
%model0 = changeRxnBounds(model0, 'EX_h_e', -1000, 'l');     % Protons (both directions)
%model0 = changeRxnBounds(model0, 'EX_hco3_e', -1000, 'l');  % Bicarbonate
%model0 = changeRxnBounds(model0, 'EX_nh4_e', -1000, 'l');   % Ammonia/ammonium


% STEP 3: NEAA media components
model0 = changeRxnBounds(model0,'EX_ala__L_e',-0.5,'l'); %Alanine
model0 = changeRxnBounds(model0,'EX_gly_e',-0.05,'l'); %Glycine
model0 = changeRxnBounds(model0,'EX_asn__L_e',-0.05,'l'); %Asparagine
model0 = changeRxnBounds(model0,'EX_gln__L_e',-0.5,'l'); %Glutamine
model0 = changeRxnBounds(model0,'EX_asp__L_e',-0.05,'l'); %Aspartate
model0 = changeRxnBounds(model0,'EX_glu__L_e',-0.05,'l'); %Glutamate from glutamic acid in media
model0 = changeRxnBounds(model0,'EX_pro__L_e',-0.5,'l'); %Proline
model0 = changeRxnBounds(model0,'EX_ser__L_e',-0.05,'l'); %Serine
% 

% STEP 4: MCDB131 componenents not in NEAAs
model0 = changeRxnBounds(model0,'EX_arg__L_e',-0.05,'l'); %Arginine
model0 = changeRxnBounds(model0,'EX_cys__L_e',-0.05,'l'); %Cysteine dihydrochloride in place of hydrochloride
model0 = changeRxnBounds(model0,'EX_his__L_e',-0.05,'l'); %Histadine
model0 = changeRxnBounds(model0,'EX_ile__L_e',-0.05,'l'); %Isoleucine
model0 = changeRxnBounds(model0,'EX_leu__L_e',-0.05,'l'); %Leucine
model0 = changeRxnBounds(model0,'EX_lys__L_e',-0.05,'l'); %Lysine
model0 = changeRxnBounds(model0,'EX_met__L_e',-0.05,'l'); %Methionine
model0 = changeRxnBounds(model0,'EX_phe__L_e',-0.05,'l'); %Phenylalanine
model0 = changeRxnBounds(model0,'EX_thr__L_e',-0.05,'l'); %Threonine
model0 = changeRxnBounds(model0,'EX_trp__L_e',-0.05,'l'); %Tryptophan
model0 = changeRxnBounds(model0,'EX_tyr__L_e',-0.05,'l'); %Tyrosine
model0 = changeRxnBounds(model0,'EX_val__L_e',-0.05,'l'); %Valine
model0 = changeRxnBounds(model0,'EX_btn_e',-0.005,'l'); %Biotin
model0 = changeRxnBounds(model0,'EX_chol_e',-0.005,'l'); %Choline from choline chloride
model0 = changeRxnBounds(model0,'EX_cl_e',-1000,'l'); %Chloride from choline chloride
model0 = changeRxnBounds(model0,'EX_pnto__R_e',-0.005,'l'); %2x pantothenate from calcium pnto
model0 = changeRxnBounds(model0,'EX_fol_e',-0.005,'l'); %Folate conc based on folinic acid
model0 = changeRxnBounds(model0,'EX_ncam_e',-0.005,'l'); %Nicotinamide/niacinamide
model0 = changeRxnBounds(model0,'EX_pydxn_e',-0.005,'l'); %Pyridoxine from pyridoxine hydrochloride
model0 = changeRxnBounds(model0,'EX_ribflv_e',-0.005,'l'); %Riboflavin
model0 = changeRxnBounds(model0,'EX_thm_e',-0.005,'l'); %Thiamine
model0 = changeRxnBounds(model0,'EX_inost_e',-0.005,'l'); %i-Inisotol/myo-Inisotol
model0 = changeRxnBounds(model0,'EX_glc__D_e',-10,'l');

% STEP 5: Oxygen - may need to play around with this
model0 = changeRxnBounds(model0,'EX_o2_e',-1000,'l'); 
model0 = changeRxnBounds(model0,'EX_o2_e', 0,'u'); %previously this was -0.0018 for some reason

% STEP 6: Trace elements and ions (may not matter)
model0 = changeRxnBounds(model0, 'EX_na1_e', -1000, 'l');      % Sodium (from NaCl + NaHCO3 + others)
model0 = changeRxnBounds(model0, 'EX_cl_e', -1000, 'l');       % Chloride (from NaCl primarily)
model0 = changeRxnBounds(model0, 'EX_k_e', -1000, 'l');          % Potassium
model0 = changeRxnBounds(model0, 'EX_ca2_e', -1000, 'l');        % Calcium
model0 = changeRxnBounds(model0, 'EX_pi_e', -1000, 'l');          % Phosphate
model0 = changeRxnBounds(model0, 'EX_fe2_e', -1000, 'l');       % Iron (ferrous)

%Turn these on for more media accurate simulation
%model0 = changeRxnBounds(model0, 'EX_sel_e', -1000, 'l');    % Selenium
%model0 = changeRxnBounds(model0, 'EX_hco3_e', -1000, 'l');       % Bicarbonate

%Turn these off for more media accurate simulation
model0 = changeRxnBounds(model0, 'EX_fol_e', -0.005, 'l');      % Folate - not normally in media
model0 = changeRxnBounds(model0, 'EX_gthrd_e', -0.05, 'l');      %  - not normally in media
model0 = changeRxnBounds(model0, 'EX_ribflv_e', -0.005, 'l');      % riboflavin - not normally in media
model0 = changeRxnBounds(model0, 'EX_peplys_e', -100, 'l');      % - not normally in media

fprintf('Exchange reactions set using Srirams labs bounds!\n');
end