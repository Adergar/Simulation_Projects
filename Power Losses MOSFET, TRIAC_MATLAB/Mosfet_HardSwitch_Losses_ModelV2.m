% MOSFET Hard Switching Losses - Half Bridge Analytical Model
% Based on: Christen & Biela, "Analytical Switching Loss Modelling based on
% Datasheet Parameters for MOSFETs in a Half-Bridge", IEEE TPEL, 2018.
%
% Devices under evaluation (select active set in MOSFET/MosNames below):
%   BSC0403NS    : Si  MOSFET , 40V  , https://www.infineon.com/dgdl/Infineon-BSC0403NS-DS-v02_01-en.pdf
%   GAN3R2-100CBE: GaN HEMT  , 100V , GaN Systems
%   GS61004B     : GaN HEMT  , 100V , GaN Systems (on-Si substrate)
%   EPC2059      : GaN HEMT  , 100V , EPC
%   EPC2207      : GaN HEMT  , 100V , EPC
%
% Sources
%  1) Christen & Biela 2018 (primary analytical model)
%     https://ieeexplore.ieee.org/document/8398432/
%  2) EPC AN030 Hard Switching Losses Calculations (GaN specific)
%     https://epc-co.com/epc/Portals/0/epc/documents/application-notes/AN030%20Hard%20Switching%20Losses%20Calculation.pdf
%  3) Hu & Biela 2024 - Fast SiC/Schottky datasheet-based model
%     https://www.researchgate.net/publication/385230811
%  4) AN10384 - Thermal calculations general reference
%  5) Toshiba AKX00831 - Diode losses
%     https://toshiba-semicon-storage.com/info/application_note_en_20210831_AKX00831.pdf

clear

% =========================================================================
%  OPTIONS
% =========================================================================

plot_analytical_losses = 'YES';
% plot_analytical_losses = 'NO';

% mode = 'AC';   % AC inverter leg
mode = 'DC';     % DC half-bridge (dead time sweep)

% mode2 = 'BOTH';
mode2 = 'ONE';

% resistance = 'Linear';   % Rds(Tj) = Rds25*(1 + 0.008*(Tj-25))
resistance = 'Exp';        % Rds(Tj) = Rds25*(1 + lambda/100)^(Tj-25)

plot_analytical_losses = strcmp(plot_analytical_losses, 'YES');
mode                   = strcmp(mode, 'AC');
mode2                  = strcmp(mode2, 'BOTH');
res_mode               = strcmp(resistance, 'Linear');

% =========================================================================
%  CONSTANTS
% =========================================================================

pi   = 3.14159265359;
accu = 1e-8;       % Convergence threshold for Rds(Tj) iteration

% =========================================================================
%  CIRCUIT PARAMETERS
% =========================================================================

fsw         = 100e3;   % Hz  , Switching frequency
Vdc         = 80;      % V   , DC bus voltage
Ron         = 47;      % Ohm , Turn-on gate resistor (external)
Roff        = 10;      % Ohm , Turn-off gate resistor (external)
Ron_driver  = 1.47;    % Ohm , Gate driver source resistance
Roff_driver = 0.55;    % Ohm , Gate driver sink resistance
td          = 51e-9;   % s   , Dead time (initial/single-point value)
D           = 0.5;     %     , Duty cycle (DC mode)
Vdrv        = 12;      % V   , Gate driver supply voltage
Cstray      = 0.2e-9;  % F   , Stray capacitance at switching node
Tamb        = 25;      % °C  , Ambient temperature
Rthca       = 35;      % °C/W, Case-to-ambient thermal resistance

% =========================================================================
%  MOSFET PARAMETER TABLE
%  Columns : Rds25[Ohm] | Rg[Ohm] | Qrr0[C] | If0[A] | Vth[V] | Vp[V]
%            Qgd[C] | V1[V] | V10[V] | Ciss[F] | Coss[F]
%            Rthjc[°C/W] | Rthja[°C/W] | a_rds100[-]
%  Notes   : V1  = body diode Vsd @ 1A
%             V10 = body diode Vsd @ 10A
%             a_rds100 = Rds(100°C)/Rds(25°C)  [dimensionless multiplier]
%             Qrr0=0 for GaN (no body diode reverse recovery)
% =========================================================================

MosNames = {'BSC0403NS' 'GAN3R2-100CBE' 'GS61004B(on-Si)' 'EPC2059' 'EPC2207'};

%            Rds25    Rg    Qrr0   If0  Vth  Vp    Qgd     V1    V10    Ciss       Coss     Rthjc Rthja a_rds100
MOSFET = [ 10e-3,    1,  50e-9,  35, 3.8, 5.7,  6e-9, 0.69, 0.76, 2100e-12, 520e-12,    1,   50,  1.50;  % BSC0403NS
           2.4e-3, 2.2,      0,   1, 1.1, 1.7, 1.7e-9,   0,    0, 1000e-12, 300e-12,  0.3,   33,  1.60;  % GAN3R2-100CBE
            16e-3, 0.9,      0,   1, 1.7, 3.5, 0.7e-9, 1.9,  2.1,  260e-12,  90e-12,  1.2,   28,  1.60;  % GS61004B(on-Si)
           6.8e-3, 0.5,      0,   1,   1, 1.9, 0.9e-9, 1.6,  1.9,  633e-12, 250e-12,  0.9,   63,  1.45;  % EPC2059
            15e-3, 0.3,      0,   1, 1.1, 2.4, 0.7e-9, 1.7,  2.4,  454e-12, 130e-12,  1.4,   72,  1.50]; % EPC2207

NumberOfMosfets = height(MOSFET);
barNo           = 1:NumberOfMosfets;

% =========================================================================
%  RESULT STORAGE ALLOCATION
% =========================================================================

mPac  = zeros(NumberOfMosfets, 7);
mPdch = zeros(NumberOfMosfets, 7);
mPdcl = zeros(NumberOfMosfets, 7);

Tjac  = zeros(1, NumberOfMosfets);
Tjdch = zeros(1, NumberOfMosfets);
Tjdcl = zeros(1, NumberOfMosfets);

twPtot_ac  = zeros(1, NumberOfMosfets);
twPtot_dch = zeros(1, NumberOfMosfets);
twPtot_dcl = zeros(1, NumberOfMosfets);

cur_range  = [1, 1.5, 2.25, 2.5, 10];  % A , DC current sweep points
lcur_range = length(cur_range);

min_power = zeros(lcur_range, 1);
min_time  = zeros(lcur_range, 1);

td_range     = 10:1:200;              % ns , Dead time sweep range
min_td_range = min(td_range) - 1;
ltd_range    = length(td_range);

mPdct = zeros(NumberOfMosfets, ltd_range, lcur_range);

% =========================================================================
%  MAIN LOOP  (dead time sweep x current sweep)
% =========================================================================

td_count = 1;
while td_count < ltd_range

    mode_count = 1;
    while (mode_count < 3 && td_count <= ltd_range)

        % ------------------------------------------------------------------
        %  Mode-specific initialisation
        % ------------------------------------------------------------------
        if mode == 1
            % AC mode: weighted current points
            cur_range  = [0.2, 2, 5, 10];
            lcur_range = length(cur_range);
            wIac       = [8, 6, 2, 1];
            wIdc       = [0, 0, 0, 0];
        else
            % DC mode: step through dead time range
            td     = td_range(td_count) * 1e-9;  % convert ns -> s
            wIac   = zeros(lcur_range);
            wIdc   = ones(lcur_range);
            wIside = ones(lcur_range);
        end

        wPtot_ac  = zeros(NumberOfMosfets, lcur_range);
        wPtot_dch = zeros(NumberOfMosfets, lcur_range);
        wPtot_dcl = zeros(NumberOfMosfets, lcur_range);

        Ptot_ac  = zeros(NumberOfMosfets, lcur_range);
        Ptot_dch = zeros(NumberOfMosfets, lcur_range);
        Ptot_dcl = zeros(NumberOfMosfets, lcur_range);

        % ------------------------------------------------------------------
        %  Current sweep
        % ------------------------------------------------------------------
        cur_count = 1;
        for cur = cur_range

            if mode == 1
                Io  = cur;
                Idc = (3/2) * Io;
            else
                Idc = cur;
                Io  = (2/3) * Idc;
            end

            % --------------------------------------------------------------
            %  Per-device calculations
            % --------------------------------------------------------------
            for z = 1:NumberOfMosfets

                % MOSFET parameter extraction from table
                Rds_on25  = MOSFET(z, 1);   % Ohm  , Rds at 25°C
                Rg_mosfet = MOSFET(z, 2);   % Ohm  , Internal gate resistance
                Qrr0      = MOSFET(z, 3);   % C    , Reverse recovery charge @ If0
                If0       = MOSFET(z, 4);   % A    , Reference diode current for Qrr0
                Vth       = MOSFET(z, 5);   % V    , Gate threshold voltage
                Vp        = MOSFET(z, 6);   % V    , Miller plateau voltage
                Qgd       = MOSFET(z, 7);   % C    , Gate-drain charge
                V1        = MOSFET(z, 8);   % V    , Body diode Vsd @ 1A
                V10       = MOSFET(z, 9);   % V    , Body diode Vsd @ 10A
                Ciss      = MOSFET(z, 10);  % F    , Input capacitance
                Coss      = MOSFET(z, 11);  % F    , Output capacitance (at Vdc)
                Rthjc     = MOSFET(z, 12);  % °C/W , Junction-to-case thermal resistance
                Rthja     = MOSFET(z, 13);  % °C/W , Junction-to-ambient thermal resistance
                a_rds100  = MOSFET(z, 14);  %  -   , Rds(100°C)/Rds(25°C) multiplier

                % ----------------------------------------------------------
                %  Pre-computed switching timing parameters
                % ----------------------------------------------------------
                Vn = Vdc;

                % Thermal coefficient from the two-point Rds model:
                %   Rds(Tj) = Rds25 * (1 + lambda/100)^(Tj-25)
                %   Solved at Tj=100: a_rds100 = (1 + lambda/100)^75
                lambda = 100 * (a_rds100^(1/75) - 1);

                % Turn-on gate path resistance (driver + external + internal)
                R_ON = Ron_driver + Ron + Rg_mosfet;

                % Turn-on timing (current rise, voltage fall)
                tri = R_ON * Ciss * log((Vdrv - Vth) / (Vdrv - Vp));  % s , Current rise time
                tfv = R_ON * Qgd  / (Vdrv - Vp);                       % s , Voltage fall time
                Con = 0.5 * (tri + tfv);                                % s , Turn-on overlap half-time

                % Turn-off gate path resistance
                R_OFF = Roff_driver + (Ron * Roff / (Ron + Roff)) + Rg_mosfet;

                % Turn-off timing (voltage rise, current fall)
                trv  = R_OFF * Qgd  / Vp;                              % s , Voltage rise time
                tfi  = R_OFF * Ciss * log(Vp / Vth);                   % s , Current fall time
                Coff = 0.5 * (trv + tfi);                              % s , Turn-off overlap half-time

                % Total output charge for both switches at Vdc (half bridge)
                Qoss = Vdc * Coss * 2;                                  % C

                % Minimum inductor current for zero-voltage switching (ZVS)
                %   Numerator  = charge required to swing both Coss + stray through Vdc
                %   Denominator = available time from dead time minus gate drive overlap
                ln1   = log(Vdrv / (Vdrv - Vth));
                ln2   = log(Vdrv / Vth);
                Ilmin = (2*Qoss + Vdc*Cstray) / (td + Ciss*(R_ON*ln1 - R_OFF*ln2));
                a     = 1 / Ilmin;   % Used in AC soft-switching integrals

                % Equivalent commutation capacitance (both Coss + stray)
                Ceq = 2*Qoss/Vdc + Cstray;

                % Reverse recovery peak current model (Si MOSFET body diode only)
                %   Solves quadratic for Crrm (peak RR current coefficient)
                k    = Qrr0 / If0;
                Crrm = (k - 0.5*tfv + sqrt((k - 0.5*tfv)^2 + 2*k*(tfv + tri))) / (tfv + tri);

                % RR overlap and tail charge time coefficients
                Conrr = 0.5 * Crrm * (tri + 2*tfv/3);
                Crr   = (1/6) * Crrm * tfv;

                % Body diode linearised I-V model: Vsd = ufo + rD*Id
                %   Interpolated from two datasheet points (V1 @ 1A, V10 @ 10A)
                ufo = (10*V1 - V10) / 9;
                rD  = (V10  - V1)  / 9;

                % ZVS boundary angle (AC mode)
                delta = asin(mn(Ilmin/Io, 1));

                % Additional timing landmarks used in duty cycle correction
                ta = R_ON  * Ciss * log(Vdrv / (Vdrv - Vp)) + R_ON  * Qgd / (Vdrv - Vp);
                tb = R_OFF * Ciss * log(Vdrv / Vth);
                tc = R_ON  * Ciss * log(Vdrv / (Vdrv - Vth));

                % ----------------------------------------------------------
                %  Loss calculations (iterative Tj convergence)
                % ----------------------------------------------------------
                [Tjac(z),  Rds_on_ac,  Pac,  Ptot_ac(z, cur_count),  ~] = ...
                    PAC(Tamb, Rds_on25, Io, td, fsw, ufo, rD, Vn, Con, Qoss, ...
                        Crr, Conrr, Rthjc, Rthca, accu, delta, Ceq, Coss, a, ...
                        res_mode, lambda, ta, tb, tc);

                [Tjdch(z), Rds_on_dch, Pdch, Ptot_dch(z, cur_count), ~] = ...
                    PDCH(Tamb, Rds_on25, Idc, td, fsw, Vn, Con, Qoss, Conrr, ...
                         Rthjc, Rthca, accu, D, res_mode, lambda, ta, tb, tc);

                [Tjdcl(z), Rds_on_dcl, Pdcl, Ptot_dcl(z, cur_count), ~] = ...
                    PDCL(Tamb, Rds_on25, Idc, td, fsw, ufo, rD, Crr, Vn, Crrm, ...
                         Rthjc, Rthca, accu, D, Coss, a, res_mode, lambda, ta, tb, tc);

                % Accumulate per-component losses into comparison matrices
                for y = 1:7
                    mPac(z, y)  = Pac(y);
                    mPdch(z, y) = Pdch(y);
                    mPdcl(z, y) = Pdcl(y);
                    mPdct(z, td_count, cur_count) = mPdct(z, td_count, cur_count) + Pdch(y) + Pdcl(y);
                end

            end % device loop

            % --------------------------------------------------------------
            %  Plotting at each current point
            % --------------------------------------------------------------
            if mode == 0
                % DC mode: plot dead time sweep summary at final iteration
                if td_count == ltd_range && cur_count == lcur_range
                    dt_pdctotal = figure;
                    figure(dt_pdctotal);
                    hold on;

                    min_power_str = sprintf('Min Power:\n');
                    for i = 1:lcur_range
                        [min_power(i), min_time(i)] = min(mPdct(1, :, i));
                        plot(td_range, mPdct(1, :, i), 'LineWidth', 2);
                        min_power_str = sprintf('%s\n%.2f A -> %.3f W -> %d ns', ...
                            min_power_str, cur_range(i), min_power(i), min_time(i) + min_td_range);
                        h = xline(min_time(i) + min_td_range, '--r');
                        h.Annotation.LegendInformation.IconDisplayStyle = 'off';
                    end
                    hold off;

                    title('MOSFET Half Bridge Total Losses vs Dead Time');
                    load_names = arrayfun(@num2str, cur_range, 'UniformOutput', false);
                    legend(load_names, 'Location', 'Best');
                    xlabel('Dead Time [ns]');
                    ylabel('Losses [W]');
                    grid on;
                    grid minor;
                    annotation('textbox', 'String', min_power_str, ...
                        'FitBoxToText', 'on', 'BackgroundColor', 'white');
                end
            end

            cur_count = cur_count + 1;
        end % current loop

        td_count   = td_count + 1;
        mode_count = mode_count + 1;

    end % mode loop
end % dead time loop


% =========================================================================
%  FUNCTIONS
% =========================================================================

% -------------------------------------------------------------------------
%  PAC  -  AC inverter leg losses (one switch, half cycle)
%  Returns: T[°C], R[Ohm array], P[W 7-element], Ptot[W], iter count
%
%  Loss components (index in P vector):
%   1: P_cfet    Channel conduction
%   2: P_cdiode  Body diode conduction during dead time
%   3: P_rr      Body diode reverse recovery tail
%   4: P_onrr    Turn-on overlap due to RR current
%   5: P_ol      Turn-on voltage/current overlap
%   6: P_coss    Coss discharge energy
%   7: P_iss     Incremental soft-switching (partial ZVS)
% -------------------------------------------------------------------------
function [T, R, P, Ptot, iter] = PAC(Tamb, Rds_on25, Io, td, fsw, ufo, rD, Vn, ...
    Con, Qoss, Crr, Conrr, Rthjc, Rthca, accu, delta, Ceq, Coss, a, ...
    res_mode, lambda, ta, tb, tc)

Rds_on(1) = Rds_on25;
i    = 1;
comp = 1;

while comp > accu

    % Conduction loss: channel (MOSFET on for half cycle minus dead times)
    P_cfet    = 0.5 * Rds_on(i) * (Io^2) * (0.5 - td*fsw);

    % Conduction loss: body diode during dead time, integrated over half cycle
    %   Includes both ZVS region (below delta) and hard-switching region
    P_cdiode  = ((1/pi) * td * fsw * (ufo*Io*(cos(delta)+1) + ...
                  (2*pi - 2*delta + sin(2*delta)) * rD*(Io^2)/4)) ...
               - (1/pi) * Vn * Ceq * fsw * (ufo*(pi/2 - delta) + rD*Io*cos(delta));

    % Turn-on overlap loss: Vdc x Id during switching transition
    P_ol      = (1/pi) * Vn * Io * fsw * Con;

    % Turn-on reverse recovery overlap: extra current from RR adds to overlap energy
    P_onrr    = (1/pi) * Conrr * Vn * Io * fsw;

    % Reverse recovery tail loss
    P_rr      = (1/pi) * Crr * Vn * Io * fsw;

    % Coss energy loss per switching cycle (both switches)
    P_coss    = 0.5 * fsw * Vn * Qoss;

    % Incremental soft-switching: partial ZVS region (Io partially swings Ceq)
    a1        = delta + 0.5*(a^2)*(Io^2)*(delta - sin(2*delta)/2) - 2*a*Io*(1 - cos(delta));
    P_iss     = (1/pi) * Coss * (Vn^2) * fsw * a1;

    Ptot_iter = P_cfet + P_cdiode + P_ol + P_onrr + P_rr + P_coss + P_iss;
    P_vec     = [P_cfet, P_cdiode, P_rr, P_onrr, P_ol, P_coss, P_iss];

    % Junction temperature and updated Rds(Tj)
    Tj = round(Tamb + Ptot_iter * (Rthjc + Rthca), 2);

    if res_mode == 1
        Rds_on(i+1) = Rds_on25 * (1 + 0.008*(Tj - 25));
    else
        Rds_on(i+1) = Rds_on25 * (1 + lambda/100)^(Tj - 25);
    end

    i    = i + 1;
    comp = Rds_on(i) - Rds_on(i-1);
    if Tj > 140
        comp = 0;  % Clamp: device at thermal limit, stop iteration
    end
end

T    = Tj;
R    = Rds_on;
P    = P_vec;
Ptot = Ptot_iter;
iter = i;
end


% -------------------------------------------------------------------------
%  PDCH  -  DC half-bridge, high-side switch losses
%  Loss components:
%   1: P_cfet    Channel conduction
%   2: P_onrr    Turn-on RR overlap
%   3: P_ol      Turn-on voltage/current overlap
%   4: P_coss    Coss discharge energy
%   5-7: zero    (no diode conduction or RR on high side in DC mode)
% -------------------------------------------------------------------------
function [T, R, P, Ptot, iter] = PDCH(Tamb, Rds_on25, Idc, td, fsw, Vn, ...
    Con, Qoss, Conrr, Rthjc, Rthca, accu, D, res_mode, lambda, ta, tb, tc)

Rds_on(1) = Rds_on25;
i    = 1;
comp = 1;

while comp > accu

    % Duty cycle corrected for gate drive overlap periods
    P_cfet  = Rds_on(i) * (Idc^2) * (D - (td + ta - tb)*fsw);

    % Turn-on overlap (voltage x current crossover)
    P_ol    = Con * Vn * Idc * fsw;

    % Turn-on RR overlap (low-side body diode recovery adds current spike)
    P_onrr  = Conrr * Vn * Idc * fsw;

    % Coss discharge (high side turns on, low-side Coss discharges into channel)
    P_coss  = fsw * Vn * Qoss;

    Ptot_iter = P_cfet + P_ol + P_onrr + P_coss;
    P_vec     = [P_cfet, P_onrr, P_ol, P_coss, 0, 0, 0];

    Tj = round(Tamb + Ptot_iter * (Rthjc + Rthca), 2);

    if res_mode == 1
        Rds_on(i+1) = Rds_on25 * (1 + 0.008*(Tj - 25));
    else
        Rds_on(i+1) = Rds_on25 * (1 + lambda/100)^(Tj - 25);
    end

    i    = i + 1;
    comp = Rds_on(i) - Rds_on(i-1);
    if Tj > 140
        comp = 0;
    end
end

T    = Tj;
R    = Rds_on;
P    = P_vec;
Ptot = Ptot_iter;
iter = i;
end


% -------------------------------------------------------------------------
%  PDCL  -  DC half-bridge, low-side switch losses
%  Loss components:
%   1: P_cfet    Channel conduction
%   2: P_cdiode  Body diode conduction during dead time
%   3: P_rr      Reverse recovery tail
%   4: P_iss     Incremental soft-switching (ZVS partial)
%   5-7: zero
% -------------------------------------------------------------------------
function [T, R, P, Ptot, iter] = PDCL(Tamb, Rds_on25, Idc, td, fsw, ufo, rD, ...
    Crr, Vn, Crrm, Rthjc, Rthca, accu, D, Coss, a, res_mode, lambda, ta, tb, tc)

Rds_on(1) = Rds_on25;
i    = 1;
comp = 1;

while comp > accu

    % Duty cycle corrected for gate drive overlap periods
    P_cfet   = Rds_on(i) * (Idc^2) * (1 - D - (td + tc - tb)*fsw);

    % Body diode conduction during both dead times per period
    P_cdiode = 2 * td * fsw * (ufo*Idc + rD*(Idc^2));

    % Reverse recovery tail (low-side diode recovers when high side turns on)
    P_rr     = Crr * Crrm * Vn * Idc * fsw;

    % Incremental soft-switching: ZVS if Idc >= Ilmin (a*Idc >= 1), else partial
    P_iss    = fsw * Coss * (Vn * mx(0, 1 - a*Idc))^2;

    Ptot_iter = P_cfet + P_cdiode + P_rr + P_iss;
    P_vec     = [P_cfet, P_cdiode, P_rr, P_iss, 0, 0, 0];

    Tj = round(Tamb + Ptot_iter * (Rthjc + Rthca), 2);

    if res_mode == 1
        Rds_on(i+1) = Rds_on25 * (1 + 0.008*(Tj - 25));
    else
        Rds_on(i+1) = Rds_on25 * (1 + lambda/100)^(Tj - 25);
    end

    i    = i + 1;
    comp = Rds_on(i) - Rds_on(i-1);
    if Tj > 140
        comp = 0;
    end
end

T    = Tj;
R    = Rds_on;
P    = P_vec;
Ptot = Ptot_iter;
iter = i;
end


% -------------------------------------------------------------------------
%  Utility: element-wise maximum (scalar)
% -------------------------------------------------------------------------
function c = mx(v1, v2)
    if v1 >= v2; c = v1; else; c = v2; end
end

% -------------------------------------------------------------------------
%  Utility: element-wise minimum (scalar)
% -------------------------------------------------------------------------
function c = mn(v1, v2)
    if v1 >= v2; c = v2; else; c = v1; end
end

% -------------------------------------------------------------------------
%  Utility: sort devices by total loss (descending) for bar chart ordering
% -------------------------------------------------------------------------
function [Ptots, mPs, Namess, Ts, mI] = mysort(Ptot, mP, Names, T, count, mode)
    mode = strcmp(mode, 'tot');
    if mode == 1
        [Ptots, I] = sort(Ptot,          'descend');
    else
        [Ptots, I] = sort(Ptot(:, count), 'descend');
    end
    mPs   = mP(I, :);
    Namess = Names(I);
    Ts    = T(I);
    mI    = I;
end

% -------------------------------------------------------------------------
%  Utility: invert a sort index (restore original device order)
% -------------------------------------------------------------------------
function inv_mat = inv_sort(I, mat, len)
    for i = 1:len
        inv_mat(I(i)) = mat(i);
    end
end
