
% wn = 2*pi*50;
% s =(w1-wrotor)/1;
% w2 = s*w1;
% sp = 0.2*s;
% Vs = Ls*abs(w1)*sqrt(ib^2 + ((L_lkg+Lm)/Lm*iaadoa)^2); %magnitude
% Is = Vs/(wn*L_lkg^2 + (R_R/s)^2);  %magnitude
% Zbase = Vs/Is;
% 
% flux = Lm*Id
% flux = (Vs/w1)*sqrt((1- (w1*L_Lkg/Zbase)^2)/(1+2*L_lkg/Lm));
% 
% Torque
% coeff = 3/2*PolePairs*(R_R/w2)*(Vs^2);
% Te =  coeff/((wn*L_lkg)^2 + (R_R/s)^2);  %5.69 Harnefors
% 
% wr_computing
% this is  integral over Ts of the (Te-Tl)/Js
% wrotor = wrotor + Tstep*(Te-Tl)/J;


% Initialize parameters
Tsim = 0.5;        % Total simulation time [seconds]
Tstep = 1e-4;   % Time step [seconds]
time = 0:Tstep:Tsim;

% Motor parameters (example values; replace with actual ones)
w1 = 2*pi*50;      % Synchronous speed [rad/s]
wn = w1;           % Nominal frequency [rad/s]
PolePairs = 2;
Rs = 1;
R_R = 0.95*Rs;
L_lkg = 15e-3;
Lm =15*L_lkg;
J = 50e-3;
Tl =0;





% Initial conditions
wrotor = 0;        % Initial rotor speed [rad/s]

% Preallocate arrays for logging (optional, useful for plotting)
wrotor_array = zeros(size(time));
Te_array = zeros(size(time));
flux_array = zeros(size(time));

% Simulation loop
for i = 1:length(time)
    % Slip
    s = (w1 - wrotor) / w1;
    w2 = s * w1;
    sp = 0.2 * s;

    % Stator voltage magnitude
    % Vs = Ls * abs(w1) * sqrt(ib^2 + ((L_lkg + Lm)/Lm * iaadoa)^2);
    Vs = 220*sqrt(2);

    % Stator current magnitude and base impedance
    Is = Vs / sqrt((wn * L_lkg)^2 + (R_R / s)^2);
    Zbase = Vs / Is;

    % Flux
    flux = (Vs / w1) * sqrt((1 - (w1 * L_lkg / Zbase)^2) / (1 + 2 * L_lkg / Lm));

    % Electromagnetic torque
    coeff = (3/2) * PolePairs * (R_R / w2) * (Vs^2);
    Te = coeff / ((wn * L_lkg)^2 + (R_R / s)^2);

    % Rotor speed update
    wrotor = wrotor + Tstep * (Te - Tl) / J;

    % Store for plotting
    wrotor_array(i) = wrotor;
    Te_array(i) = Te;
    flux_array(i) = flux;
end

% Optional: plot results
figure;

subplot(3,1,1); plot(time, wrotor_array); ylabel('Rotor Speed (rad/s)'); grid on;
ylim([0,330]);
title('Steady state analysis')
subplot(3,1,2); plot(time, Te_array); ylabel('Torque (Nm)'); grid on;
ylim([-20,120]);
subplot(3,1,3); plot(time, flux_array); ylabel('Flux'); xlabel('Time (s)'); grid on;
ylim([0,1.1]);
