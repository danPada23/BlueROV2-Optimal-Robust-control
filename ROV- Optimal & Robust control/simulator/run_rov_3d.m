function run_rov_3d(t_sim, X_sim, sea_state)
    % Estrazione stati (supponendo che le prime 6 righe siano eta)
    x     = X_sim(1,:);
    y     = X_sim(2,:);
    z     = X_sim(3,:);
    phi   = X_sim(4,:);
    theta = X_sim(5,:);
    psi   = X_sim(6,:);
    
    % Creazione Finestra Unica
    fig_main = figure('Name', 'BlueROV2 Simulation', 'NumberTitle', 'off', 'Color', 'w', 'Position', [100, 100, 1200, 600]);
    
    % --- Subplot 1: Animazione 3D ---
    ax_3d = subplot(2, 2, [1 3]);
    view(3); grid on; hold on;
    xlabel('X (Surge) [m]'); ylabel('Y (Sway) [m]'); zlabel('Z (Heave) [m]');
    title('BlueROV2 3D View');
    xlim([-2, 2]); ylim([-2, 2]); zlim([-2, 2]);
    
    % Disegno del volume d'acqua e del fondale (superficie a z = 0, fondale a z = -2)
    
    % Volume del mare (blocco 3D trasparente senza la faccia inferiore per non coprire la sabbia)
    W_V = [
        -2, -2, -2;
         2, -2, -2;
         2,  2, -2;
        -2,  2, -2;
        -2, -2,  0; % Superficie dell'acqua a z=0
         2, -2,  0;
         2,  2,  0;
        -2,  2,  0
    ];
    % Faccie: lati e coperchio (esclusa la base 1 2 3 4)
    W_F = [1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8; 5 6 7 8];
    patch('Vertices', W_V, 'Faces', W_F, 'FaceColor', [0.2 0.6 1.0], 'FaceAlpha', 0.15, 'EdgeColor', 'none');

    % Fondale sabbioso
    patch([-2 2 2 -2], [-2 -2 2 2], [-2 -2 -2 -2], [0.8 0.7 0.5], 'FaceAlpha', 1, 'EdgeColor', 'none');

    % Caricamento del modello STL
    try
        [filepath,~,~] = fileparts(mfilename('fullpath'));
        stl_file = fullfile(filepath, 'BlueRov2.stl');
        fv = stlread(stl_file);
        % Centra e scala l'STL
        v = fv.Points;
        v = v - mean(v); % Centra rispetto all'origine
        scale_factor = 0.5 / max(abs(v(:))); % Scala in modo che la dimensione max sia 0.5m
        v = v * scale_factor;
        
        % Colora di grigio
        h_patch = patch('Faces', fv.ConnectivityList, 'Vertices', v, ...
                        'FaceColor', [0.6 0.6 0.6], 'EdgeColor', 'none', ...
                        'FaceLighting', 'gouraud', 'AmbientStrength', 0.15);
        camlight('headlight');
        material('dull');
    catch
        disp('STL non trovato o errore lettura. Disegno box di default.');
        rov_length = 0.45; rov_width  = 0.33; rov_height = 0.25;
        V_base = [ -rov_length/2, -rov_width/2, -rov_height/2;
                    rov_length/2, -rov_width/2, -rov_height/2;
                    rov_length/2,  rov_width/2, -rov_height/2;
                   -rov_length/2,  rov_width/2, -rov_height/2;
                   -rov_length/2, -rov_width/2,  rov_height/2;
                    rov_length/2, -rov_width/2,  rov_height/2;
                    rov_length/2,  rov_width/2,  rov_height/2;
                   -rov_length/2,  rov_width/2,  rov_height/2 ];
        Faces = [1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8; 1 2 3 4; 5 6 7 8];
        v = V_base;
        h_patch = patch('Vertices', V_base, 'Faces', Faces, 'FaceColor', [0.6 0.6 0.6], 'FaceAlpha', 1);
    end

    % --- Subplot 2: Grafici degli errori di posizione ---
    % Calcolo dinamico dei limiti Y per renderli "più sensibili"
    max_pos = max(max(abs([x; y; z])));
    pos_lim = max(max_pos * 1.5, 0.05); % Limite minimo di 5cm
    
    max_att = max(max(abs(rad2deg([phi; theta; psi]))));
    att_lim = max(max_att * 1.5, 1.0); % Limite minimo di 1 grado
    
    ax_pos = subplot(2, 2, 2);
    hold on; grid on;
    h_x = plot(t_sim(1), x(1), 'r', 'LineWidth', 1.5);
    h_y = plot(t_sim(1), y(1), 'g', 'LineWidth', 1.5);
    h_z = plot(t_sim(1), z(1), 'b', 'LineWidth', 1.5);
    legend('X', 'Y', 'Z'); title('Position Error');
    xlim([0 t_sim(end)]); ylim([-pos_lim pos_lim]);

    % --- Subplot 3: Grafici degli errori di assetto ---
    ax_att = subplot(2, 2, 4);
    hold on; grid on;
    h_phi = plot(t_sim(1), rad2deg(phi(1)), 'r', 'LineWidth', 1.5);
    h_theta = plot(t_sim(1), rad2deg(theta(1)), 'g', 'LineWidth', 1.5);
    h_psi = plot(t_sim(1), rad2deg(psi(1)), 'b', 'LineWidth', 1.5);
    legend('Roll', 'Pitch', 'Yaw'); title('Attitude Error [deg]');
    xlim([0 t_sim(end)]); ylim([-att_lim att_lim]);

    % Animation loop (downsample for speed)
    downsample = max(1, floor(length(t_sim)/500)); 
    for k = 1:downsample:length(t_sim)
        % Matrice di rotazione da angoli di Eulero (Z-Y-X convention)
        cphi = cos(phi(k)); sphi = sin(phi(k));
        cth  = cos(theta(k)); sth  = sin(theta(k));
        cpsi = cos(psi(k)); spsi = sin(psi(k));
        
        R_z = [cpsi -spsi 0; spsi cpsi 0; 0 0 1];
        R_y = [cth 0 sth; 0 1 0; -sth 0 cth];
        R_x = [1 0 0; 0 cphi -sphi; 0 sphi cphi];
        R = R_z * R_y * R_x;
        
        % Ruota e trasla i vertici del modello
        v_rot = (R * v')';
        v_new = v_rot + repmat([x(k), y(k), z(k)], size(v, 1), 1);
        
        % Aggiorna la patch 3D
        set(h_patch, 'Vertices', v_new);
        
        % Aggiorna i grafici
        set(h_x, 'XData', t_sim(1:k), 'YData', x(1:k));
        set(h_y, 'XData', t_sim(1:k), 'YData', y(1:k));
        set(h_z, 'XData', t_sim(1:k), 'YData', z(1:k));
        
        set(h_phi, 'XData', t_sim(1:k), 'YData', rad2deg(phi(1:k)));
        set(h_theta, 'XData', t_sim(1:k), 'YData', rad2deg(theta(1:k)));
        set(h_psi, 'XData', t_sim(1:k), 'YData', rad2deg(psi(1:k)));
        
        drawnow;
    end
    disp('Animation Complete!');
end
