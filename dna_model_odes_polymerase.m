%% dna_model_odes_polymerase.m
% Функция-решатель для моделирования воздействия полимеразы
% Сила прикладывается локально в районе текущей позиции полимеразы
% с гауссовским профилем и осцилляцией во времени

function dydt = dna_model_odes_polymerase(t, y, n, seq, I, R, K, k12, beta, ...
                                           alpha_fric, gamma_bb, gamma_st0, k12z, h, alpha, ...
                                           E_AT, E_GC, M_ext, ...
                                           polymerase_start, polymerase_speed, ...
                                           polymerase_width, oscillation_freq, F0)

    %% 1. Разделение переменных
    phi1 = y(1:n);
    phi2 = y(n+1:2*n);
    z1 = y(2*n+1:3*n);
    z2 = y(3*n+1:4*n);
    dphi1 = y(4*n+1:5*n);
    dphi2 = y(5*n+1:6*n);
    dz1 = y(6*n+1:7*n);
    dz2 = y(7*n+1:8*n);
    
    %% 2. Инициализация производных
    ddphi1 = zeros(n, 1);
    ddphi2 = zeros(n, 1);
    ddz1 = zeros(n, 1);
    ddz2 = zeros(n, 1);
    
    %% 3. Внешние силы (базовые)
    % Вращательная диссипация + крутящий момент
    F1 = -beta(seq(:,1))' .* dphi1 + M_ext;
    F2 = -beta(seq(:,2))' .* dphi2 + M_ext;
    
    % Продольная диссипация
    F1z = -alpha_fric(seq(:,1))' .* dz1;
    F2z = -alpha_fric(seq(:,2))' .* dz2;
    
    %% 4. СПЕЦИАЛЬНАЯ ПРОДОЛЬНАЯ СИЛА ОТ ПОЛИМЕРАЗЫ
    current_pos = polymerase_start + polymerase_speed * t;   % позиция полимеразы
    
    for i = 1:n
        dist_to_poly = abs(i - current_pos);
        if dist_to_poly < polymerase_width
            force_magnitude = F0 * ...
                exp(-dist_to_poly^2 / (2*polymerase_width^2)) * ...
                sin(2*pi*oscillation_freq * t);
            
            F1z(i) = F1z(i) + force_magnitude;
            F2z(i) = F2z(i) + force_magnitude;
        end
    end
    
    %% 5. Разрыв водородных связей (δⁱ)
    delta = ones(n, 1);
    for i = 1:n
        b1 = seq(i,1);
        b2 = seq(i,2);
        if (b1==1 && b2==2) || (b1==2 && b2==1)
            E_max = E_AT;
        else
            E_max = E_GC;
        end
        E_bond = E_max * (1 - cos(phi1(i)-phi2(i))) / 2;
        if E_bond < 0.1 * E_max || abs(phi1(i)-phi2(i)) > pi/2
            delta(i) = 0;
        end
    end
    
    %% 6. Разрыв сахаро-фосфатного остова (δ_zⁱ)
    stretch_threshold = 1.7;
    stretch_ratio1 = abs(diff(z1)) / h;
    stretch_ratio2 = abs(diff(z2)) / h;
    
    delta_z1 = ones(n-1, 1);
    delta_z2 = ones(n-1, 1);
    delta_z1(stretch_ratio1 > stretch_threshold) = 0;
    delta_z2(stretch_ratio2 > stretch_threshold) = 0;
    
    delta_z1_full = [1; delta_z1; 1];
    delta_z2_full = [1; delta_z2; 1];
    
    eps_reg = 1e-20;
    
    %% 7. Основной цикл
    for i = 1:n
        b1 = seq(i,1);
        b2 = seq(i,2);
        
        %% 7.1 Уравнения для φ (углы)
        tors1_left = 0; tors1_right = 0;
        tors2_left = 0; tors2_right = 0;
        
        if i > 1 && delta_z1_full(i-1) > 0.5
            dz = max(abs(z1(i)-z1(i-1)), eps_reg);
            expf = exp(-alpha*(dz - h));
            tors1_left = K(b1) * h / dz * expf * (phi1(i-1)-phi1(i));
        end
        if i < n && delta_z1_full(i) > 0.5
            dz = max(abs(z1(i+1)-z1(i)), eps_reg);
            expf = exp(-alpha*(dz - h));
            tors1_right = K(b1) * h / dz * expf * (phi1(i+1)-phi1(i));
        end
        
        if i > 1 && delta_z2_full(i-1) > 0.5
            dz = max(abs(z2(i)-z2(i-1)), eps_reg);
            expf = exp(-alpha*(dz - h));
            tors2_left = K(b2) * h / dz * expf * (phi2(i-1)-phi2(i));
        end
        if i < n && delta_z2_full(i) > 0.5
            dz = max(abs(z2(i+1)-z2(i)), eps_reg);
            expf = exp(-alpha*(dz - h));
            tors2_right = K(b2) * h / dz * expf * (phi2(i+1)-phi2(i));
        end
        
        % Взаимодействие между цепями
        if delta(i) > 0.5
            pair1 = -(k12(b1)*R(b1)*(R(b1)+R(b2))*sin(phi1(i)) - ...
                      k12(b1)*R(b1)*R(b2)*sin(phi1(i)-phi2(i)));
            pair2 = -(-k12(b2)*R(b2)*(R(b1)+R(b2))*sin(phi2(i)) + ...
                      k12(b2)*R(b1)*R(b2)*sin(phi1(i)-phi2(i)));
        else
            pair1 = 0; pair2 = 0;
        end
        
        ddphi1(i) = (tors1_left + tors1_right + pair1 + F1(i)) / I(b1);
        ddphi2(i) = (tors2_left + tors2_right + pair2 + F2(i)) / I(b2);
        
        %% 7.2 Уравнения для z (продольные)
        stretch_left = 0; stretch_right = 0;
        
        if i > 1 && delta_z1_full(i-1) > 0.5
            dz = z1(i) - z1(i-1);
            x = alpha*(dz - h);
            xi = 2*exp(-2*x) - exp(-x);
            stretch_left = -delta_z1_full(i-1) * (gamma_bb + gamma_st0 * xi) * (dz - h);
        end
        if i < n && delta_z1_full(i) > 0.5
            dz = z1(i+1) - z1(i);
            x = alpha*(dz - h);
            xi = 2*exp(-2*x) - exp(-x);
            stretch_right = delta_z1_full(i) * (gamma_bb + gamma_st0 * xi) * (dz - h);
        end
        
        if delta(i) > 0.5
            pair_z = -k12z(b1) * (z1(i) - z2(i));
        else
            pair_z = 0;
        end
        
        ddz1(i) = (stretch_left + stretch_right + pair_z + F1z(i)) / (I(b1)/R(b1)^2);
        
        % Вторая цепь
        stretch_left = 0; stretch_right = 0;
        
        if i > 1 && delta_z2_full(i-1) > 0.5
            dz = z2(i) - z2(i-1);
            x = alpha*(dz - h);
            xi = 2*exp(-2*x) - exp(-x);
            stretch_left = -delta_z2_full(i-1) * (gamma_bb + gamma_st0 * xi) * (dz - h);
        end
        if i < n && delta_z2_full(i) > 0.5
            dz = z2(i+1) - z2(i);
            x = alpha*(dz - h);
            xi = 2*exp(-2*x) - exp(-x);
            stretch_right = delta_z2_full(i) * (gamma_bb + gamma_st0 * xi) * (dz - h);
        end
        
        if delta(i) > 0.5
            pair_z = k12z(b2) * (z1(i) - z2(i));
        else
            pair_z = 0;
        end
        
        ddz2(i) = (stretch_left + stretch_right + pair_z + F2z(i)) / (I(b2)/R(b2)^2);
    end
    
    %% 8. Формирование вектора производных
    dydt = [dphi1; dphi2; dz1; dz2; ddphi1; ddphi2; ddz1; ddz2];
end