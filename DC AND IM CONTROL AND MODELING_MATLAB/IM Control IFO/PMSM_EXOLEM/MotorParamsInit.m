%%
clc;
clear;
close all;
%% Motor Type and Control Type
Motor = 'PMSM';
% Motor = 'ACIM';
ControlMode = 'Sensored';
% ControlMode = 'Sensorless';

% Open the IFO sxl model
if strcmp(Motor,'ACIM')
    AC_MODEL_IFO;
elseif strcmp(Motor,'PMSM')
    AC_MODEL_IFO_PMSM;
end
%% Run the .m
filename = "IFO_CONTROL_STRUCTS.mat";
load(filename);

% Motor Params
%% we = (num_poles)*wm/2
if strcmp(Motor,'ACIM')
    PolePairs = 2; % Pole pairs
    Rs = 1;        % Stator resistance
    R_R = 0.95*Rs; % Rotor resistance
    L_lkg = 15e-3; % Leakage inductance
    Lm =15*L_lkg;  % Magnetizing inductance, computed to be 15 times greater than the leakage inductance in Henry
    flux_nom = 0.9287; % Wb
    id_nom = flux_nom/Lm;
    J = 10e-3/PolePairs;   % inertia kg/m2
    b1 = 0/PolePairs;      % friction coefficient @ wr i.e b*wr
    b2 = 0/PolePairs;      % friction coefficient @ wr^2 i.e b*wr*wr
elseif strcmp(Motor,'PMSM')
    PolePairs = 10; % Pole pairs ( 20 poles )
    Rs = 2.5e-3;        % Stator resistance
    R_R = 0;       % PMSM has no rotor resistance
    Ls = 8e-6; % Leakage inductance
    Ld = Ls; 
    Lq = Ls;
    Flux_Magnet = 0.7071*6.37e-3; % Vs
    J = 1e-3/PolePairs;   % inertia kg/m2
    b1 = 1e-2/PolePairs;      % friction coefficient @ wr i.e b*wr
    b2 = 0/PolePairs;      % friction coefficient @ wr^2 i.e b*wr*wr
end

%% Controller Params
fsampling  = 30e3;
wsampling = 2*pi*fsampling;

%% PI Controller Parameters
if strcmp(Motor,'ACIM')
trc = 1e-3;  % ms range
ac = log(9)/trc;  % current controller  bandwidth
if ac>0.04*wsampling
    ac = 0.04*wsampling;
end
trs = 250e-3;  % hundrends of ms range
as = log(9)/trs;
if as>0.1*ac
as = 0.1*ac; % speed controller bandwidth
end

% Flux estimation PLL filter
al= 20*(R_R/Lm);
if al+200>ac
    al = (1/8)*ac;
end
tf_pll = tf(al,[1 al]);
bode(tf_pll)


% Be careful this are estimates of the L_lks R_R and Rs
CC_Ki = ac*ac*L_lkg;
CC_Kp = ac*L_lkg;
Ra = ac*L_lkg - (R_R + Rs);

% Speed controller parameters (pg 172)
% Below lines are included in the controller because of the flux_estimate
% used
asJ = as*J;
as2J = as*as*J;
flux_for_speed_ctrl = (3/2)*PolePairs*flux_nom;
ba = (as*J - b1 - b2)/flux_for_speed_ctrl;
SP_Ki = (J*(as^2))/flux_for_speed_ctrl;
SP_Kp = (J*as)/flux_for_speed_ctrl;

elseif strcmp(Motor,'PMSM')
trc = 0.5e-3; % ms range
ac = log(9)/trc;  % current controller  bandwidth
if ac>0.04*wsampling
    ac = 0.04*wsampling;
end
trs = 80e-3;  % hundrends of ms range
as = log(9)/trs;
if as>0.1*ac
as = 0.1*ac; % speed controller bandwidth
end

% EMF estimation PLL filter
al= 10*as;
if al<10*(b1/J)
    al = 10*as;
end
tf_pll = tf(al,[1 al]);
bode(tf_pll)


%% Be careful this are estimates of the L_lks R_R and Rs
CC_Ki = ac*ac*Ls;
CC_Kp = ac*Ls;
Ra = ac*Ls - (Rs);

%% Speed controller parameters (pg 172)
% Below lines are included in the controller because of the flux_estimate
% used02
asJ = as*J;
as2J = as*as*J;
flux_for_speed_ctrl = (3/2)*PolePairs*Flux_Magnet;
ba = (as*J - b1 - b2)/flux_for_speed_ctrl;
SP_Ki = (J*(as^2))/flux_for_speed_ctrl;
SP_Kp = (J*as)/flux_for_speed_ctrl;

end

%Converter Parameters
Vdc = 56; % As if input is a full bridge single phase
Vmax = Vdc/sqrt(3); % SVPWM : Amplitude of the fundamental is Vdc/srqt(3);


