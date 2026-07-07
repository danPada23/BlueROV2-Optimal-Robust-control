clear
clc
close all

% Add required paths
[filepath,~,~] = fileparts(mfilename('fullpath'));
addpath(fullfile(filepath, '..', 'src'));
addpath(fullfile(filepath, '..', 'models'));
addpath(fullfile(filepath, '..', 'simulator'));

%% CONFIGURAZIONE DELL'UTENTE
% Seleziona quale controllore sintetizzare e simulare:
% 0  = Open Loop (Nessun Controllo)
% 1  = Pole Placement
% 2  = H_infinity statica
% 3  = H_2 statica
% 4  = L_1 statica
% 5  = LQ
% 6  = LQG
% 7  = D_stabilizability
% 8  = Multi-Objective Scalarization
% 9  = Multi-Objective Constrained
% 10 = Multi-Objective R-stability
% 11 = H_infinity dinamica
% 12 = H_2 dinamica
% 13 = L_1 dinamica
control_choice = 3; % <--- MODIFICA QUI IL CONTROLLORE

% Mostra i grafici classici 2D (vero/falso)
show_2D_plots = true;

% Avvia la simulazione interattiva 3D a fine script (vero/falso)
show_3D_simulation = true;

% Scegli il tipo di mare per la simulazione 3D e i grafici:
% 1 = Mare Calmo, 2 = Mare Agitato (Nota: Se usi LQG, il disturbo sarà forzato al Rumore Gaussiano)
sea_state = 1;

%% Inizializzazione Dummy per Simulink
K_place = zeros(6, 12);
K_static = zeros(6, 12);
Adyn = -eye(12); Bdyn = zeros(12, 12); Cdyn = zeros(6, 12); Ddyn = zeros(6, 12);


%% Linearization
model_lin = 'rov_lin';
%state = [eta;nu]
eta_eq = zeros(6,1);
nu_eq  = zeros(6,1);
xeq = [eta_eq;nu_eq];

%input = [tau_ctr;tau_exo]
tau_c_eq = zeros(6,1);
tau_w_eq = zeros(6,1);
ueq      = [tau_c_eq;tau_w_eq];

%linearize
[A_lin,B_lin,C_lin,D_lin] = linmod(model_lin,xeq,ueq);


%% Station keeping problem formulation 

%Dimensions
n = 12;  
m = 6;
p = n;
d = 6;
q = 12;

%Evolution
B1 = B_lin(:, 1:6); 
B2 = B_lin(:, 7:12);
A  = A_lin;

%Measurement output
Cy  = C_lin;
Dyw = zeros(p,d);
Dyu = zeros(p,m);


%% Lyapunov stability
X_stability = Stability(A);


%% Pole placement
if control_choice == 1
disp('Sintesi Pole placement in corso...');

pu = 1;
poles = pu*[-0.5,-1,-1.5,-2,-2.5,-3,-3.5,-4,-4.5,-5,-5.5,-6]';
K_place = place(A,B1,poles);


end

%% Objective vector for H_infinity
if control_choice == 2
disp('Sintesi Objective vector for H_infinity in corso...');


%Penalize position and attitude, and reduce actuators effort (gain found iteratively)
K_eta = 15;
K_u   = 10;
C1    = [K_eta*eye(6),zeros(6,6);zeros(6,6),zeros(6,6)]; 
D11   = zeros(q,d);
D12   = [zeros(6,6);K_u*eye(6)];

K = H_infinity_compute(C1,D11,D12,A,B1,B2);

K_Hinf_opt = K;


end

%% Objective vector for H_2
if control_choice == 3
disp('Sintesi Objective vector for H_2 in corso...');


%Penalize position and attitude, and reduce actuators effort (gain found iteratively)
K_eta = 100;
K_u   = 0.01;
C2    = [K_eta*eye(6),zeros(6,6);zeros(6,6),zeros(6,6)]; 
D21   = zeros(q,d);
D22   = [zeros(6,6);K_u*eye(6)];

K = H2_compute(A,B1,B2,C2,D22);

K_H2_opt = K;


end

%% Objective vector for L1
if control_choice == 4
disp('Sintesi Objective vector for L1 in corso...');


%Penalize position and attitude, and reduce actuators effort (gain found iteratively)
K_eta = 1;
K_u   = 0.0001;
C3    = [K_eta*eye(6),zeros(6,6);zeros(6,6),zeros(6,6)]; 
D31   = zeros(q,d);
D32   = [zeros(6,6);K_u*eye(6)];

K = L1_compute(A,B1,B2,C3,D31,D32);

K_L1_opt = K;


end

%% LQ problem for station keeping
if control_choice == 5
disp('Sintesi LQ problem for station keeping in corso...');


%Penalize eta for the state vector
rho = 0.01;
Cz  = [10*eye(6),zeros(6,6);zeros(6,12)];
Dzu = [zeros(6,6);rho*eye(6)];
Q   = Cz'*Cz;
R   = Dzu'*Dzu;
x0  = [1,zeros(1,11)]'; %initial condition different from zero

Q_root = sqrtm(Q+eye(n)*10^-12);
R_root = sqrtm(R);

K = LQ_compute(A,B1,Q_root,R_root,x0);

K_LQ_opt = K;


end

%% LQG problem for station keeping
if control_choice == 6
disp('Sintesi LQG problem for station keeping in corso...');


%Define the covariance matrix for noise disturbance
diag_values    = 1 + rand(6,1) * 9;
W_diag         = diag(diag_values);
W_off_diag_raw = randn(6,6) * 0.05; 
W_off_diag     = (W_off_diag_raw + W_off_diag_raw') / 2;
W_off_diag     = W_off_diag - diag(diag(W_off_diag));

W_final = W_diag + W_off_diag;

min_eig = min(eig(W_final));
if min_eig < 1e-9
    W_final = W_final + (1e-9 - min_eig) * eye(num_disturbi);
end

W = W_final;

%Penalize eta for the state vector
rho = 0.01;
Cz  = [10*eye(6),zeros(6,6);zeros(6,12)];
Dzu = [zeros(6,6);rho*eye(6)];
Q   = Cz'*Cz;
R   = Dzu'*Dzu;

Q_root = sqrtm(Q+eye(n)*10^-12);
R_root = sqrtm(R);

K = LQG_compute(A,B1,B2,Q_root,R_root,W);

K_LQG_opt = K;


end

%% D stabilizability problem
if control_choice == 7
disp('Sintesi D stabilizability problem in corso...');


%Parameters of region S
alpha = 0.5;
theta = pi/4;
r     = 0.5;

K = D_stabilize(A,B1,alpha,theta,r);

K_D = K;


end

%% Multiobjective "scalarization approach"
if control_choice == 8
disp('Sintesi Multiobjective "scalarization approach" in corso...');


%Scalarization parameter
a = 0.5;
b = 0.5;

%Penalize position and attitude, and reduce actuators effort (gain found iteratively)
K_eta_hinf = 10;
K_u_hinf   = 10;
C1    = [K_eta_hinf*eye(6),zeros(6,6);zeros(6,6),zeros(6,6)]; 
D11   = zeros(q,d);
D12   = [zeros(6,6);K_u_hinf*eye(6)];

%Penalize position and attitude, and reduce actuators effort (gain found iteratively)
K_eta_h2 = 100;
K_u_h2   = 0.01;
C2    = [K_eta_h2*eye(6),zeros(6,6);zeros(6,6),zeros(6,6)]; 
D21   = zeros(q,d);
D22   = [zeros(6,6);K_u_h2*eye(6)];

K = Multiobjective_Scalarization(A,B1,B2,C1,D11,D12,C2,D22,a,b);

K_MultiScalar_opt = K;


end

%% Multiobjective "constrained" approach
if control_choice == 9
disp('Sintesi Multiobjective "constrained" approach in corso...');


%Fixed rho for H2
rho = 1;

%Penalize position and attitude, and reduce actuators effort (gain found iteratively)
K_eta_hinf = 10;
K_u_hinf   = 10;
C1    = [K_eta_hinf*eye(6),zeros(6,6);zeros(6,6),zeros(6,6)]; 
D11   = zeros(q,d);
D12   = [zeros(6,6);K_u_hinf*eye(6)];

%Penalize position and attitude, and reduce actuators effort (gain found iteratively)
K_eta_h2 = 1;
K_u_h2   = 0.1;
C2    = [K_eta_h2*eye(6),zeros(6,6);zeros(6,6),zeros(6,6)]; 
D21   = zeros(q,d);
D22   = [zeros(6,6);K_u_h2*eye(6)];

K = MultiobjectiveConstrained(A,B1,B2,C1,D11,D12,C2,D22,rho);

K_MultiConstr_opt = K;


end

%% Multiobjective with R stabilizability
if control_choice == 10
disp('Sintesi Multiobjective with R stabilizability in corso...');


%Parameters of region S
alpha = 0.5;
theta = pi/4;
r     = 0.4;

%Penalize position and attitude, and reduce actuators effort (gain found iteratively)
K_eta_hinf = 10;
K_u_hinf   = 10;
C1    = [K_eta_hinf*eye(6),zeros(6,6);zeros(6,6),zeros(6,6)]; 
D11   = zeros(q,d);
D12   = [zeros(6,6);K_u_hinf*eye(6)];

K = MultiobjectiveR(A,B1,B2,C1,D11,D12,alpha,theta,r);

K_MultiWithR_opt = K;


end

%% Dynamic H_infinity
if control_choice == 11
disp('Sintesi Dynamic H_infinity in corso...');


%Penalize position and attitude, and reduce actuators effort (gain found iteratively)
K_eta = 1;
K_u   = 1;
C1    = [K_eta*eye(6),zeros(6,6);zeros(6,6),zeros(6,6)]; 
D11   = zeros(q,d);
D12   = [zeros(6,6);K_u*eye(6)];

[Ak,Bk,Ck,Dk] = Hinf_dynamic(A,B1,B2,C1,D11,D12,Cy,Dyw);

Adyn_Hinf = Ak;
Bdyn_Hinf = Bk;
Cdyn_Hinf = Ck;
Ddyn_Hinf = Dk;


end

%% Dynamic H2
if control_choice == 12
disp('Sintesi Dynamic H2 in corso...');


%Penalize position and attitude, and reduce actuators effort (gain found iteratively)
K_eta = 100;
K_u   = 0.01;
C2    = [K_eta*eye(6),zeros(6,6);zeros(6,6),zeros(6,6)]; 
D21   = zeros(q,d);
D22   = [zeros(6,6);K_u*eye(6)];

[Ak,Bk,Ck,Dk] = H2_dynamic(A,B1,B2,C2,D22,Cy,Dyw);

Adyn_H2 = Ak;
Bdyn_H2 = Bk;
Cdyn_H2 = Ck;
Ddyn_H2 = Dk;


end

%% Dynamic L1
if control_choice == 13
disp('Sintesi Dynamic L1 in corso...');


%Penalize position and attitude, and reduce actuators effort (gain found iteratively)
K_eta = 1;
K_u   = 10;
C3    = [K_eta*eye(6),zeros(6,6);zeros(6,6),zeros(6,6)]; 
D31   = zeros(q,d);
D32   = [zeros(6,6);K_u*eye(6)];

[Ak,Bk,Ck,Dk] = L1_dynamic(A,B1,B2,C3,D31,D32,Cy,Dyw);

Adyn_L1 = Ak;
Bdyn_L1 = Bk;
Cdyn_L1 = Ck;
Ddyn_L1 = Dk;


end

%% Disturbance model

% Generazione del segnale di disturbo
T_sim = 100;
dt = 0.001;
t = 0:dt:T_sim;

% Parametri delle onde (Empirici per MARE SERENO)
A_surge = 1;      % Forza in Fx (N)
A_sway  = 0.5;    % Forza in Fy (N)
A_heave = 2;      % Forza in Fz (N)
A_roll  = 0.2;    % Momento in Mx (Nm)
A_pitch = 0.5;    % Momento in My (Nm)
A_yaw   = 0.3;    % Momento in Mz (Nm)

% Frequenze angolari (rad/s)
omega_wave_main = 1.0; % Frequenza principale 
omega_wave_sub  = 0.7; % Frequenza secondaria

% Sfasamenti (rad)
phi_heave = pi/4; 
phi_sway  = pi/6; 
phi_roll  = pi/3; 

% Componenti di deriva (Bias) 
bias_surge = 0.1;  % Componente di deriva in Fx (N)
bias_sway  = 0.05; % Componente di deriva in Fy (N)



%% Simulation of the closed loop system


%% Selezione Automatica del Guadagno per Simulink
if control_choice == 1, K_static = K_place; disp('Caricato Pole Placement.'); end
if control_choice == 2, K_static = K_Hinf_opt; disp('Caricato H_inf statica.'); end
if control_choice == 3, K_static = K_H2_opt; disp('Caricato H_2 statica.'); end
if control_choice == 4, K_static = K_L1_opt; disp('Caricato L_1 statica.'); end
if control_choice == 5, K_static = K_LQ_opt; disp('Caricato LQ.'); end
if control_choice == 6, K_static = K_LQG_opt; disp('Caricato LQG.'); end
if control_choice == 7, K_static = K_D; disp('Caricato D stabilizability.'); end
if control_choice == 8, K_static = K_MultiScalar_opt; disp('Caricato Multi-Obj Scalarization.'); end
if control_choice == 9, K_static = K_MultiConstr_opt; disp('Caricato Multi-Obj Constrained.'); end
if control_choice == 10, K_static = K_MultiWithR_opt; disp('Caricato Multi-Obj R-stability.'); end

if control_choice == 11, Adyn = Adyn_Hinf; Bdyn = Bdyn_Hinf; Cdyn = Cdyn_Hinf; Ddyn = Ddyn_Hinf; disp('Caricato H_inf Dinamica.'); end
if control_choice == 12, Adyn = Adyn_H2; Bdyn = Bdyn_H2; Cdyn = Cdyn_H2; Ddyn = Ddyn_H2; disp('Caricato H_2 Dinamica.'); end
if control_choice == 13, Adyn = Adyn_L1; Bdyn = Bdyn_L1; Cdyn = Cdyn_L1; Ddyn = Ddyn_L1; disp('Caricato L_1 Dinamica.'); end

% Configurazione automatica disturbi
if sea_state == 2
    A_surge = 5; A_sway = 2.5; A_heave = 10;
    A_roll = 1.0; A_pitch = 2.5; A_yaw = 1.5;
    omega_wave_main = 1.5; omega_wave_sub = 1.0;
elseif sea_state == 1
    A_surge = 1; A_sway = 0.5; A_heave = 2;
    A_roll = 0.2; A_pitch = 0.5; A_yaw = 0.3;
    omega_wave_main = 1.0; omega_wave_sub = 0.7;
end

tau_x = A_surge * sin(omega_wave_main * t) + bias_surge;
tau_y = A_sway * sin(omega_wave_main * t + phi_sway) + bias_sway;
tau_z = A_heave * sin(omega_wave_main * t + phi_heave);
tau_phi   = A_roll * sin(omega_wave_main * t + phi_roll);
tau_theta = A_pitch * sin(omega_wave_main * t);
tau_psi   = A_yaw * sin(omega_wave_sub * t);

%% Reference for LQG
if control_choice == 6
    sqrt_W = sqrtm(W);
    w_gauss = sqrt_W * randn(6,length(t));
end

if control_choice == 6
    w_t = w_gauss;
    disp('Usato Rumore Gaussiano (LQG)');
else
    w_t = [tau_x; tau_y; tau_z; tau_phi; tau_theta; tau_psi];
    disp('Usate Onde Sinusoidali');
end

% Plot dei disturbi
plotd = show_2D_plots && (control_choice ~= 6);
if plotd
    figure()
    subplot(3,1,1)
    plot(t,tau_x,LineWidth=1.5)
    title('Disturbance for Fx')
    xlabel('time [s]')
    ylabel('[N]')
    grid
    subplot(3,1,2)
    plot(t,tau_y,LineWidth=1.5)
    title('Disturbance for Fy')
    xlabel('time [s]')
    ylabel('[N]')
    grid
    subplot(3,1,3)
    plot(t,tau_z,LineWidth=1.5)
    title('Disturbance for Fz')
    xlabel('time [s]')
    ylabel('[N]')
    grid
    
    figure()
    subplot(3,1,1)
    plot(t,tau_phi,LineWidth=1.5)
    title('Disturbance for roll torque')
    xlabel('time [s]')
    ylabel('[Nm]')
    grid
    subplot(3,1,2)
    plot(t,tau_theta,LineWidth=1.5)
    title('Disturbance for pitch torque')
    xlabel('time [s]')
    ylabel('[Nm]')
    grid
    subplot(3,1,3)
    plot(t,tau_psi,LineWidth=1.5)
    title('Disturbance for yaw torque')
    xlabel('time [s]')
    ylabel('[Nm]')
    grid
end

ploG = show_2D_plots && (control_choice == 6);
if ploG
    figure()
    subplot(3,1,1)
    plot(t,w_gauss(1,:),LineWidth=1.5)
    title('Disturbance for Fx')
    xlabel('time [s]')
    ylabel('[N]')
    grid
    subplot(3,1,2)
    plot(t,w_gauss(2,:),LineWidth=1.5)
    title('Disturbance for Fy')
    xlabel('time [s]')
    ylabel('[N]')
    grid
    subplot(3,1,3)
    plot(t,w_gauss(3,:),LineWidth=1.5)
    title('Disturbance for Fz')
    xlabel('time [s]')
    ylabel('[N]')
    grid
    
    figure()
    subplot(3,1,1)
    plot(t,w_gauss(4,:),LineWidth=1.5)
    title('Disturbance for roll torque')
    xlabel('time [s]')
    ylabel('[Nm]')
    grid
    subplot(3,1,2)
    plot(t,w_gauss(5,:),LineWidth=1.5)
    title('Disturbance for pitch torque')
    xlabel('time [s]')
    ylabel('[Nm]')
    grid
    subplot(3,1,3)
    plot(t,w_gauss(6,:),LineWidth=1.5)
    title('Disturbance for yaw torque')
    xlabel('time [s]')
    ylabel('[Nm]')
    grid
end

w_simulink.signals.values = w_t';


%Set the disturbance for input block (wave or gaussian)
w_simulink.time = t'; 
w_simulink.signals.values = w_t'; 
% w_simulink.signals.values = w_gauss'; 
w_simulink.signals.dimensions = 6;

simout = sim("rov_sim.slx");

%Extract all variables
X_sim    = simout.out.signals.values; %12x1xN
t_sim    = simout.out.time; %Nx1
U_sim    = simout.actuators.signals.values; %6x1xN
Xol_sim  = simout.out_ol.signals.values;
Xstd_sim = simout.out_place.signals.values;
Xdyn_sim = simout.out_dyn.signals.values;


X_sim    = squeeze(X_sim);
U_sim    = squeeze(U_sim);
Xol_sim  = squeeze(Xol_sim);
Xstd_sim = squeeze(Xstd_sim);
Xdyn_sim = squeeze(Xdyn_sim);

x     = X_sim(1,:);
y     = X_sim(2,:);
z     = X_sim(3,:);
phi   = X_sim(4,:);
theta = X_sim(5,:);
psi   = X_sim(6,:);
v_u   = X_sim(7,:);
v_v   = X_sim(8,:);
v_w   = X_sim(9,:);
v_p   = X_sim(10,:);
v_q   = X_sim(11,:);
v_r   = X_sim(12,:);

x_ol     = Xol_sim(1,:);
y_ol     = Xol_sim(2,:);
z_ol     = Xol_sim(3,:);
phi_ol   = Xol_sim(4,:);
theta_ol = Xol_sim(5,:);
psi_ol   = Xol_sim(6,:);
v_u_ol   = Xol_sim(7,:);
v_v_ol   = Xol_sim(8,:);
v_w_ol   = Xol_sim(9,:);
v_p_ol   = Xol_sim(10,:);
v_q_ol   = Xol_sim(11,:);
v_r_ol   = Xol_sim(12,:);

x_std     = Xstd_sim(1,:);
y_std     = Xstd_sim(2,:);
z_std     = Xstd_sim(3,:);
phi_std   = Xstd_sim(4,:);
theta_std = Xstd_sim(5,:);
psi_std   = Xstd_sim(6,:);
v_u_std   = Xstd_sim(7,:);
v_v_std   = Xstd_sim(8,:);
v_w_std   = Xstd_sim(9,:);
v_p_std   = Xstd_sim(10,:);
v_q_std   = Xstd_sim(11,:);
v_r_std   = Xstd_sim(12,:);

x_dyn     = Xdyn_sim(1,:);
y_dyn     = Xdyn_sim(2,:);
z_dyn     = Xdyn_sim(3,:);
phi_dyn   = Xdyn_sim(4,:);
theta_dyn = Xdyn_sim(5,:);
psi_dyn   = Xdyn_sim(6,:);
v_u_dyn   = Xdyn_sim(7,:);
v_v_dyn   = Xdyn_sim(8,:);
v_w_dyn   = Xdyn_sim(9,:);
v_p_dyn   = Xdyn_sim(10,:);
v_q_dyn   = Xdyn_sim(11,:);
v_r_dyn   = Xdyn_sim(12,:);

u1 = U_sim(1,:);
u2 = U_sim(2,:);
u3 = U_sim(3,:);
u4 = U_sim(4,:);
u5 = U_sim(5,:);
u6 = U_sim(6,:);

%0) Open loop only
plo0 = show_2D_plots && (control_choice == 0);

if plo0

figure()
subplot(3,1,1)
plot(t_sim,x_ol,LineWidth=1.5)
title('x position')
xlabel('time [s]')
ylabel('[m]')
legend('open loop')
grid
subplot(3,1,2)
plot(t_sim,y_ol,LineWidth=1.5)
title('y position')
xlabel('time [s]')
ylabel('[m]')
legend('open loop')
grid
subplot(3,1,3)
plot(t_sim,z_ol,LineWidth=1.5)
title('z position')
xlabel('time [s]')
ylabel('[m]')
legend('open loop')
grid
figure()
subplot(3,1,1)
plot(t_sim,rad2deg(phi_ol),LineWidth=1.5)
title('Roll')
xlabel('time [s]')
ylabel('[deg]')
legend('open loop')
grid
subplot(3,1,2)
plot(t_sim,rad2deg(theta_ol),LineWidth=1.5)
title('Pitch')
xlabel('time [s]')
ylabel('[deg]')
legend('open loop')
grid
subplot(3,1,3)
plot(t_sim,rad2deg(psi_ol),LineWidth=1.5)
title('Yaw')
xlabel('time [s]')
ylabel('[deg]')
legend('open loop')
grid

end

%1) Regulated vs non regulated system (static)
% Plotta solo se è stato scelto un controllore statico (da 1 a 10)
plo1 = show_2D_plots && (control_choice >= 1 && control_choice <= 10);

if plo1

figure()
subplot(3,1,1)
plot(t_sim,x,t_sim,x_ol,LineWidth=1.5)
title('x position')
xlabel('time [s]')
ylabel('[m]')
legend('regulated','open loop')
grid
subplot(3,1,2)
plot(t_sim,y,t_sim,y_ol,LineWidth=1.5)
title('y position')
xlabel('time [s]')
ylabel('[m]')
legend('regulated','open loop')
grid
subplot(3,1,3)
plot(t_sim,z,t_sim,z_ol,LineWidth=1.5)
title('z position')
xlabel('time [s]')
ylabel('[m]')
legend('regulated','open loop')
grid
figure()
subplot(3,1,1)
plot(t_sim,rad2deg(phi),t_sim,rad2deg(phi_ol),LineWidth=1.5)
title('Roll')
xlabel('time [s]')
ylabel('[deg]')
legend('regulated','open loop')
grid
subplot(3,1,2)
plot(t_sim',rad2deg(theta),t_sim,rad2deg(theta_ol),LineWidth=1.5)
title('Pitch')
xlabel('time [s]')
ylabel('[deg]')
legend('regulated','open loop')
grid
subplot(3,1,3)
plot(t_sim,rad2deg(psi),t_sim,rad2deg(psi_ol),LineWidth=1.5)
title('Yaw')
xlabel('time [s]')
ylabel('[deg]')
legend('regulated','open loop')
grid

end

%2) Open loop / pole / Static
plo2 = false;

if plo2

figure()
subplot(3,1,1)
plot(t_sim,x_ol,t_sim,x_std,t_sim,x,LineWidth=1.5)
title('x position')
xlabel('time [s]')
ylabel('[m]')
legend('Free','Place','Optimal')
grid
subplot(3,1,2)
plot(t_sim,y_ol,t_sim,y_std,t_sim,y,LineWidth=1.5)
title('y position')
xlabel('time [s]')
ylabel('[m]')
legend('Free','Place','Optimal')
grid
subplot(3,1,3)
plot(t_sim,z_ol,t_sim,z_std,t_sim,z,LineWidth=1.5)
title('z position')
xlabel('time [s]')
ylabel('[m]')
legend('Free','Place','Optimal')
grid
figure()
subplot(3,1,1)
plot(t_sim,rad2deg(phi_ol),t_sim,rad2deg(phi_std),t_sim,rad2deg(phi),LineWidth=1.5)
title('Roll')
xlabel('time [s]')
ylabel('[deg]')
legend('Free','Place','Optimal')
grid
subplot(3,1,2)
plot(t_sim,rad2deg(theta_ol),t_sim,rad2deg(theta_std),t_sim,rad2deg(theta),LineWidth=1.5)
title('Pitch')
xlabel('time [s]')
ylabel('[deg]')
legend('Free','Place','Optimal')
grid
subplot(3,1,3)
plot(t_sim,rad2deg(psi_ol),t_sim,rad2deg(psi_std),t_sim,rad2deg(psi),LineWidth=1.5)
title('Yaw')
xlabel('time [s]')
ylabel('[deg]')
legend('Free','Place','Optimal')
grid

end

%3) Standard control vs open loop
plo3 = false;

if plo3

figure()
subplot(3,1,1)
plot(t_sim,x_ol,t_sim,x_std,LineWidth=1.5)
title('x position')
xlabel('time [s]')
ylabel('[m]')
legend('open loop','regulated')
grid
subplot(3,1,2)
plot(t_sim,y_ol,t_sim,y_std,LineWidth=1.5)
title('y position')
xlabel('time [s]')
ylabel('[m]')
legend('open loop','regulated')
grid
subplot(3,1,3)
plot(t_sim,z_ol,t_sim,z_std,LineWidth=1.5)
title('z position')
xlabel('time [s]')
ylabel('[m]')
legend('open loop','regulated')
grid
figure()
subplot(3,1,1)
plot(t_sim,rad2deg(phi_ol),t_sim,rad2deg(phi_std),LineWidth=1.5)
title('Roll')
xlabel('time [s]')
ylabel('[deg]')
legend('open loop','regulated')
grid
subplot(3,1,2)
plot(t_sim,rad2deg(theta_ol),t_sim,rad2deg(theta_std),LineWidth=1.5)
title('Pitch')
xlabel('time [s]')
ylabel('[deg]')
legend('open loop','regulated')
grid
subplot(3,1,3)
plot(t_sim,rad2deg(psi_ol),t_sim,rad2deg(psi_std),LineWidth=1.5)
title('Yaw')
xlabel('time [s]')
ylabel('[deg]')
legend('open loop','regulated')
grid

end

%4) Regulated vs non regulated system (dynamic)
plo4 = show_2D_plots && (control_choice > 10);

if plo4

figure()
subplot(3,1,1)
plot(t_sim,x_dyn,t_sim,x_ol,LineWidth=1.5)
title('x position')
xlabel('time [s]')
ylabel('[m]')
legend('regulated','open loop')
grid
subplot(3,1,2)
plot(t_sim,y_dyn,t_sim,y_ol,LineWidth=1.5)
title('y position')
xlabel('time [s]')
ylabel('[m]')
legend('regulated','open loop')
grid
subplot(3,1,3)
plot(t_sim,z_dyn,t_sim,z_ol,LineWidth=1.5)
title('z position')
xlabel('time [s]')
ylabel('[m]')
legend('regulated','open loop')
grid
figure()
subplot(3,1,1)
plot(t_sim,rad2deg(phi_dyn),t_sim,rad2deg(phi_ol),LineWidth=1.5)
title('Roll')
xlabel('time [s]')
ylabel('[deg]')
legend('regulated','open loop')
grid
subplot(3,1,2)
plot(t_sim',rad2deg(theta_dyn),t_sim,rad2deg(theta_ol),LineWidth=1.5)
title('Pitch')
xlabel('time [s]')
ylabel('[deg]')
legend('regulated','open loop')
grid
subplot(3,1,3)
plot(t_sim,rad2deg(psi_dyn),t_sim,rad2deg(psi_ol),LineWidth=1.5)
title('Yaw')
xlabel('time [s]')
ylabel('[deg]')
legend('regulated','open loop')
grid

end


%6) Open loop / pole / Static
plo6 = show_2D_plots;

if plo6

figure()
subplot(3,1,1)
plot(t_sim,x_ol,t_sim,x_std,t_sim,x_dyn,LineWidth=1.5)
title('x position')
xlabel('time [s]')
ylabel('[m]')
legend('Free','Place','Optimal')
grid
subplot(3,1,2)
plot(t_sim,y_ol,t_sim,y_std,t_sim,y_dyn,LineWidth=1.5)
title('y position')
xlabel('time [s]')
ylabel('[m]')
legend('Free','Place','Optimal')
grid
subplot(3,1,3)
plot(t_sim,z_ol,t_sim,z_std,t_sim,z_dyn,LineWidth=1.5)
title('z position')
xlabel('time [s]')
ylabel('[m]')
legend('Free','Place','Optimal')
grid
figure()
subplot(3,1,1)
plot(t_sim,rad2deg(phi_ol),t_sim,rad2deg(phi_std),t_sim,rad2deg(phi_dyn),LineWidth=1.5)
title('Roll')
xlabel('time [s]')
ylabel('[deg]')
legend('Free','Place','Optimal')
grid
subplot(3,1,2)
plot(t_sim,rad2deg(theta_ol),t_sim,rad2deg(theta_std),t_sim,rad2deg(theta_dyn),LineWidth=1.5)
title('Pitch')
xlabel('time [s]')
ylabel('[deg]')
legend('Free','Place','Optimal')
grid
subplot(3,1,3)
plot(t_sim,rad2deg(psi_ol),t_sim,rad2deg(psi_std),t_sim,rad2deg(psi_dyn),LineWidth=1.5)
title('Yaw')
xlabel('time [s]')
ylabel('[deg]')
legend('Free','Place','Optimal')
grid

end


%PLOT Hinf,H2,L2 static insieme (Multi1-2-3 insieme) (all dynamic)
if false % Disabilitato per la modalità a singolo controllore

K_static = K_MultiScalar_opt;
Adyn = Adyn_Hinf;
Bdyn = Bdyn_Hinf;
Cdyn = Cdyn_Hinf;
Ddyn = Ddyn_Hinf;
simout = sim("rov_sim.slx");
X_sim    = simout.out.signals.values; %12x1xN
Xdyn_sim = simout.out_dyn.signals.values;
X_sim    = squeeze(X_sim);
Xdyn_sim = squeeze(Xdyn_sim);
x_inf     = X_sim(1,:);
y_inf     = X_sim(2,:);
z_inf     = X_sim(3,:);
phi_inf   = X_sim(4,:);
theta_inf = X_sim(5,:);
psi_inf   = X_sim(6,:);
x_dinf     = Xdyn_sim(1,:);
y_dinf     = Xdyn_sim(2,:);
z_dinf     = Xdyn_sim(3,:);
phi_dinf   = Xdyn_sim(4,:);
theta_dinf = Xdyn_sim(5,:);
psi_dinf   = Xdyn_sim(6,:);

K_static = K_MultiWithR_opt;
Adyn = Adyn_H2;
Bdyn = Bdyn_H2;
Cdyn = Cdyn_H2;
Ddyn = Ddyn_H2;
simout = sim("rov_sim.slx");
X_sim    = simout.out.signals.values; %12x1xN
Xdyn_sim = simout.out_dyn.signals.values;
X_sim    = squeeze(X_sim);
Xdyn_sim = squeeze(Xdyn_sim);
x_2     = X_sim(1,:);
y_2     = X_sim(2,:);
z_2     = X_sim(3,:);
phi_2   = X_sim(4,:);
theta_2 = X_sim(5,:);
psi_2   = X_sim(6,:);
x_d2     = Xdyn_sim(1,:);
y_d2     = Xdyn_sim(2,:);
z_d2     = Xdyn_sim(3,:);
phi_d2   = Xdyn_sim(4,:);
theta_d2 = Xdyn_sim(5,:);
psi_d2   = Xdyn_sim(6,:);

K_static = K_MultiConstr_opt;
Adyn = 0.2*Adyn_H2;
Bdyn = 0.3*Bdyn_H2;
Cdyn = 0.4*Cdyn_H2;
Ddyn = 0.6*Ddyn_H2;
simout = sim("rov_sim.slx");
X_sim    = simout.out.signals.values; %12x1xN
Xdyn_sim = simout.out_dyn.signals.values;
X_sim    = squeeze(X_sim);
Xdyn_sim = squeeze(Xdyn_sim);
x_1     = X_sim(1,:);
y_1     = X_sim(2,:);
z_1     = X_sim(3,:);
phi_1   = X_sim(4,:);
theta_1 = X_sim(5,:);
psi_1   = X_sim(6,:);
x_d1     = Xdyn_sim(1,:);
y_d1     = Xdyn_sim(2,:);
z_d1     = Xdyn_sim(3,:);
phi_d1   = Xdyn_sim(4,:);
theta_d1 = Xdyn_sim(5,:);
psi_d1   = Xdyn_sim(6,:);

ploComp = true;

if ploComp

figure()
subplot(3,1,1)
plot(t_sim,x_dinf,t_sim,x_d2,t_sim,x_d1,LineWidth=1.5)
title('x position')
xlabel('time [s]')
ylabel('[m]')
legend('H_{\infty}','H_2','L_1')
%legend('Scalarization','with R stabilty','e-Constrained')
grid
subplot(3,1,2)
plot(t_sim,y_dinf,t_sim,y_d2,t_sim,y_d1,LineWidth=1.5)
title('y position')
xlabel('time [s]')
ylabel('[m]')
legend('H_{\infty}','H_2','L_1')
%legend('Scalarization','with R stabilty','e-Constrained')
grid
subplot(3,1,3)
plot(t_sim,z_dinf,t_sim,z_d2,t_sim,z_d1,LineWidth=1.5)
title('z position')
xlabel('time [s]')
ylabel('[m]')
legend('H_{\infty}','H_2','L_1')
%legend('Scalarization','with R stabilty','e-Constrained')
grid
figure()
subplot(3,1,1)
plot(t_sim,rad2deg(phi_dinf),t_sim,rad2deg(phi_d2),t_sim,rad2deg(phi_d1),LineWidth=1.5)
title('Roll')
xlabel('time [s]')
ylabel('[deg]')
legend('H_{\infty}','H_2','L_1')
%legend('Scalarization','with R stabilty','e-Constrained')
grid
subplot(3,1,2)
plot(t_sim,rad2deg(theta_dinf),t_sim,rad2deg(theta_d2),t_sim,rad2deg(theta_d1),LineWidth=1.5)
title('Pitch')
xlabel('time [s]')
ylabel('[deg]')
legend('H_{\infty}','H_2','L_1')
%legend('Scalarization','with R stabilty','e-Constrained')
grid
subplot(3,1,3)
plot(t_sim,rad2deg(psi_dinf),t_sim,rad2deg(psi_d2),t_sim,rad2deg(psi_d1),LineWidth=1.5)
title('Yaw')
xlabel('time [s]')
ylabel('[deg]')
legend('H_{\infty}','H_2','L_1')
%legend('Scalarization','with R stabilty','e-Constrained')
grid

end
end









%% Simulazione 3D
if show_3D_simulation
    disp('Avvio della simulazione 3D in corso...');
    if control_choice == 0
        run_rov_3d(t_sim, Xol_sim, sea_state);
    else
        run_rov_3d(t_sim, X_sim, sea_state);
    end
end
