clear
clc
close all

% Add required paths
[filepath,~,~] = fileparts(mfilename('fullpath'));
addpath(fullfile(filepath, '..', 'src'));
addpath(fullfile(filepath, '..', 'models'));
addpath(fullfile(filepath, '..', 'simulator'));

%% CONFIGURAZIONE DELL'UTENTE
% Seleziona quale controllore ROBUSTO sintetizzare e simulare:
% 0 = Open Loop (Nessun Controllo)
% 1 = H_infinity robust control
% 2 = H_2 robust control
% 3 = L1 robust control
control_choice = 1; % <--- MODIFICA QUI IL CONTROLLORE

% Mostra i grafici classici 2D (vero/falso)
show_2D_plots = true;

% Avvia la simulazione interattiva 3D a fine script (vero/falso)
show_3D_simulation = true;

% Scegli il tipo di mare per la simulazione 3D e i grafici:
% 1 = Mare Calmo, 2 = Mare Agitato
sea_state = 1;

% Scegli quale dei 4 vertici del modello incerto simulare nel 3D:
% 1 = V1, 2 = V2, 3 = V3, 4 = V4
vertex_choice = 4;

%% Inizializzazione Dummy per Simulink
K_robust = zeros(6, 12);


%% Robust control for l=2 uncertain parameters

%Suppose 5% of uncertainty for Mass and Coriolis matrices
un1 = 0.2;
un2 = 0.2;

%Create a convex combination of 2^l vertices for polytopic model
Vertex1 = [-un1,-un2];
Vertex2 = [-un1,un2];
Vertex3 = [un1,-un2];
Vertex4 = [un1,un2];

%Linearize in order to get matrices Ai,B1i,B2i,Ci,Di for each vertex
model_lin = 'rov_lin_robust';

%state = [eta;nu]
eta_eq = zeros(6,1);
nu_eq  = zeros(6,1);
xeq = [eta_eq;nu_eq];

%input = [tau_ctr;tau_exo]
tau_c_eq = zeros(6,1);
tau_w_eq = zeros(6,1);
ueq      = [tau_c_eq;tau_w_eq];

%1)
Vertex = Vertex1;
[A_1,B_1,C_1,D_1] = linmod(model_lin,xeq,ueq);
B1_1 = B_1(:, 1:6);  
B2_1 = B_1(:, 7:12);

%2)
Vertex = Vertex2;
[A_2,B_2,C_2,D_2] = linmod(model_lin,xeq,ueq);
B1_2 = B_2(:, 1:6);  
B2_2 = B_2(:, 7:12);

%3)
Vertex = Vertex3;
[A_3,B_3,C_3,D_3] = linmod(model_lin,xeq,ueq);
B1_3 = B_3(:, 1:6);  
B2_3 = B_3(:, 7:12);

%4)
Vertex = Vertex4;
[A_4,B_4,C_4,D_4] = linmod(model_lin,xeq,ueq);
B1_4 = B_4(:, 1:6);  
B2_4 = B_4(:, 7:12);

%Dimensions
n = 12;  
m = 6;
p = n;
d = 6;
q = 12;

%Matrices for every vertices
A_total.A_1 = A_1;
A_total.A_2 = A_2;
A_total.A_3 = A_3;
A_total.A_4 = A_4;

B1_total.B1_1 = B1_1;
B1_total.B1_2 = B1_2;
B1_total.B1_3 = B1_3;
B1_total.B1_4 = B1_4;

B2_total.B2_1 = B2_1;
B2_total.B2_2 = B2_2;
B2_total.B2_3 = B2_3;
B2_total.B2_4 = B2_4;


%% H_infinity robust control
if control_choice == 1
disp('Sintesi H_infinity robust control in corso...');


%Penalize position and attitude, and reduce actuators effort (gain found iteratively)
K_eta = 1;
K_u   = 10;
C1    = [K_eta*eye(6),zeros(6,6);zeros(6,6),zeros(6,6)]; 
D11   = zeros(q,d);
D12   = [zeros(6,6);K_u*eye(6)];

K = H_infinity_robust(C1,D11,D12,A_total,B1_total,B2_total);

K_Hinf_robust = K;


end

%% H_2 robust control
if control_choice == 2
disp('Sintesi H_2 robust control in corso...');


%Penalize position and attitude, and reduce actuators effort (gain found iteratively)
K_eta = 100;
K_u   = 0.01;
C2    = [K_eta*eye(6),zeros(6,6);zeros(6,6),zeros(6,6)]; 
D21   = zeros(q,d);
D22   = [zeros(6,6);K_u*eye(6)];

K = H2_robust(A_total,B1_total,B2_total,C2,D22);

K_H2_robust = K;


end

%% L1 robust control
if control_choice == 3
disp('Sintesi L1 robust control in corso...');


%Penalize position and attitude, and reduce actuators effort (gain found iteratively)
K_eta = 10;
K_u   = 0.1;
C3    = [K_eta*eye(6),zeros(6,6);zeros(6,6),zeros(6,6)]; 
D31   = zeros(q,d);
D32   = [zeros(6,6);K_u*eye(6)];

K = L1_robust(A_total,B1_total,B2_total,C3,D31,D32);

K_L1_robust = K;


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
if control_choice == 1, K_robust = K_Hinf_robust; disp('Caricato H_inf Robust.'); end
if control_choice == 2, K_robust = K_H2_robust; disp('Caricato H_2 Robust.'); end
if control_choice == 3, K_robust = K_L1_robust; disp('Caricato L_1 Robust.'); end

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
w_t = [tau_x; tau_y; tau_z; tau_phi; tau_theta; tau_psi];

plotd = show_2D_plots;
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


%% Simulation of the closed loop system

%Set the disturbance for input block (wave or gaussian)
w_simulink.time = t'; 
w_simulink.signals.values = w_t'; 
w_simulink.signals.dimensions = 6;


%Open loop foreach vertex

Vertex = Vertex1;
simout = sim("rov_sim_rob.slx");
t_sim  = simout.outrobol.time; %Nx1
X_sim = simout.outrobol.signals.values; %12x1xN
X_K = simout.outrob.signals.values; %12x1xN

X_sim = squeeze(X_sim);
X_K = squeeze(X_K);

x_ol1     = X_sim(1,:);
y_ol1     = X_sim(2,:);
z_ol1     = X_sim(3,:);
phi_ol1   = X_sim(4,:);
theta_ol1 = X_sim(5,:);
psi_ol1   = X_sim(6,:);

x_1     = X_K(1,:);
y_1     = X_K(2,:);
z_1     = X_K(3,:);
phi_1   = X_K(4,:);
theta_1 = X_K(5,:);
psi_1   = X_K(6,:);


Vertex = Vertex2;
simout = sim("rov_sim_rob.slx");
X_sim = simout.outrobol.signals.values; %12x1xN
X_K = simout.outrob.signals.values; %12x1xN

X_sim = squeeze(X_sim);
X_K = squeeze(X_K);

x_ol2     = X_sim(1,:);
y_ol2     = X_sim(2,:);
z_ol2     = X_sim(3,:);
phi_ol2   = X_sim(4,:);
theta_ol2 = X_sim(5,:);
psi_ol2   = X_sim(6,:);

x_2     = X_K(1,:);
y_2     = X_K(2,:);
z_2     = X_K(3,:);
phi_2   = X_K(4,:);
theta_2 = X_K(5,:);
psi_2   = X_K(6,:);

Vertex = Vertex3;
simout = sim("rov_sim_rob.slx");
X_sim = simout.outrobol.signals.values; %12x1xN
X_K = simout.outrob.signals.values; %12x1xN

X_sim = squeeze(X_sim);
X_K = squeeze(X_K);

x_ol3     = X_sim(1,:);
y_ol3     = X_sim(2,:);
z_ol3     = X_sim(3,:);
phi_ol3   = X_sim(4,:);
theta_ol3 = X_sim(5,:);
psi_ol3   = X_sim(6,:);

x_3     = X_K(1,:);
y_3     = X_K(2,:);
z_3     = X_K(3,:);
phi_3   = X_K(4,:);
theta_3 = X_K(5,:);
psi_3   = X_K(6,:);

Vertex = Vertex4;
simout = sim("rov_sim_rob.slx");
X_sim = simout.outrobol.signals.values; %12x1xN
X_K = simout.outrob.signals.values; %12x1xN

X_sim = squeeze(X_sim);
X_K = squeeze(X_K);

x_ol4     = X_sim(1,:);
y_ol4     = X_sim(2,:);
z_ol4     = X_sim(3,:);
phi_ol4   = X_sim(4,:);
theta_ol4 = X_sim(5,:);
psi_ol4   = X_sim(6,:);

x_4     = X_K(1,:);
y_4     = X_K(2,:);
z_4     = X_K(3,:);
phi_4   = X_K(4,:);
theta_4 = X_K(5,:);
psi_4   = X_K(6,:);

%2) Open loop v1,v2,v3,v4
ploOlRob = show_2D_plots && (control_choice == 0);

if ploOlRob

figure()
subplot(3,1,1)
plot(t_sim,x_ol1,t_sim,x_ol2,t_sim,x_ol3,t_sim,x_ol4,LineWidth=1.5)
title('x position')
xlabel('time [s]')
ylabel('[m]')
legend('V1','V2','V3','V4')
grid
subplot(3,1,2)
plot(t_sim,y_ol1,t_sim,y_ol2,t_sim,y_ol3,t_sim,y_ol4,LineWidth=1.5)
title('y position')
xlabel('time [s]')
ylabel('[m]')
legend('V1','V2','V3','V4')
grid
subplot(3,1,3)
plot(t_sim,z_ol1,t_sim,z_ol2,t_sim,z_ol3,t_sim,z_ol4,LineWidth=1.5)
title('z position')
xlabel('time [s]')
ylabel('[m]')
legend('V1','V2','V3','V4')
grid
figure()
subplot(3,1,1)
plot(t_sim,rad2deg(phi_ol1),t_sim,rad2deg(phi_ol2),t_sim,rad2deg(phi_ol3),t_sim,rad2deg(phi_ol4),LineWidth=1.5)
title('Roll')
xlabel('time [s]')
ylabel('[deg]')
legend('V1','V2','V3','V4')
grid
subplot(3,1,2)
plot(t_sim,rad2deg(theta_ol1),t_sim,rad2deg(theta_ol2),t_sim,rad2deg(theta_ol3),t_sim,rad2deg(theta_ol4),LineWidth=1.5)
title('Pitch')
xlabel('time [s]')
ylabel('[deg]')
legend('V1','V2','V3','V4')
grid
subplot(3,1,3)
plot(t_sim,rad2deg(psi_ol1),t_sim,rad2deg(psi_ol2),t_sim,rad2deg(psi_ol3),t_sim,rad2deg(psi_ol4),LineWidth=1.5)
title('Yaw')
xlabel('time [s]')
ylabel('[deg]')
legend('V1','V2','V3','V4')
grid

end

%Regulated respons with robust K
ploRob = show_2D_plots && (control_choice ~= 0);

if ploRob

figure()
subplot(3,1,1)
plot(t_sim,x_1,t_sim,x_2,t_sim,x_3,t_sim,x_4,LineWidth=1.5)
title('x position')
xlabel('time [s]')
ylabel('[m]')
legend('V1','V2','V3','V4')
grid
subplot(3,1,2)
plot(t_sim,y_1,t_sim,y_2,t_sim,y_3,t_sim,y_4,LineWidth=1.5)
title('y position')
xlabel('time [s]')
ylabel('[m]')
legend('V1','V2','V3','V4')
grid
subplot(3,1,3)
plot(t_sim,z_1,t_sim,z_2,t_sim,z_3,t_sim,z_4,LineWidth=1.5)
title('z position')
xlabel('time [s]')
ylabel('[m]')
legend('V1','V2','V3','V4')
grid
figure()
subplot(3,1,1)
plot(t_sim,rad2deg(phi_1),t_sim,rad2deg(phi_2),t_sim,rad2deg(phi_3),t_sim,rad2deg(phi_4),LineWidth=1.5)
title('Roll')
xlabel('time [s]')
ylabel('[deg]')
legend('V1','V2','V3','V4')
grid
subplot(3,1,2)
plot(t_sim,rad2deg(theta_1),t_sim,rad2deg(theta_2),t_sim,rad2deg(theta_3),t_sim,rad2deg(theta_4),LineWidth=1.5)
title('Pitch')
xlabel('time [s]')
ylabel('[deg]')
legend('V1','V2','V3','V4')
grid
subplot(3,1,3)
plot(t_sim,rad2deg(psi_1),t_sim,rad2deg(psi_2),t_sim,rad2deg(psi_3),t_sim,rad2deg(psi_4),LineWidth=1.5)
title('Yaw')
xlabel('time [s]')
ylabel('[deg]')
legend('V1','V2','V3','V4')
grid

end



%% Simulazione 3D
if show_3D_simulation
    fprintf('Avvio della simulazione 3D in corso per il Vertex %d...\n', vertex_choice);
    
    % Ricostruisco le matrici di stato per il vertice scelto
    if vertex_choice == 1
        X_sim_3d = [x_ol1; y_ol1; z_ol1; phi_ol1; theta_ol1; psi_ol1];
        X_K_3d   = [x_1; y_1; z_1; phi_1; theta_1; psi_1];
    elseif vertex_choice == 2
        X_sim_3d = [x_ol2; y_ol2; z_ol2; phi_ol2; theta_ol2; psi_ol2];
        X_K_3d   = [x_2; y_2; z_2; phi_2; theta_2; psi_2];
    elseif vertex_choice == 3
        X_sim_3d = [x_ol3; y_ol3; z_ol3; phi_ol3; theta_ol3; psi_ol3];
        X_K_3d   = [x_3; y_3; z_3; phi_3; theta_3; psi_3];
    else
        X_sim_3d = [x_ol4; y_ol4; z_ol4; phi_ol4; theta_ol4; psi_ol4];
        X_K_3d   = [x_4; y_4; z_4; phi_4; theta_4; psi_4];
    end

    if control_choice == 0
        run_rov_3d(t_sim, X_sim_3d, sea_state);
    else
        run_rov_3d(t_sim, X_K_3d, sea_state);
    end
end

