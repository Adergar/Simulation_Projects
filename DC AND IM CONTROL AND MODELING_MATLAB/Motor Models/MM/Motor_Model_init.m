% cd = dir('E:\PROMETHEUS\Books\ELECTRIC MOTORS_AND_DRIVES\Electric Motor Modelling\Motor_Model_TD');

P  = 20 ;  % number of poles
Ld = 0.00000135;
Lq = 0.00000135;
Rs = 0.00250;

wsrc = 1000*pi*2;

Tload = 4;
J =0.00001;                % inertia. Vital role in starting current , together with load

flux_linkage_PM = 2.5e-3; 

K = 4/(3*P);

%DC LINK 
Vdc = 56;  % 56V
Vsat = Vdc/sqrt(3); % SVPWM MAX Output Voltage

%Imax 
Imax = 500;


Fc = 20e3;
Tsample  = 1e-6;

