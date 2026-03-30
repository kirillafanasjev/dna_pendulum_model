%% run_dna_simulation.m
% Основной скрипт для запуска моделирования ДНК
% С возможностью выбора типа воздействия:
%   - Торсионный момент (torque)
%   - Постоянная продольная сила (constant)
%   - Синусоидальная продольная сила (sinusoidal)
%   - Импульсная продольная сила (pulse)
%   - Растяжение концов цепи (ends)
%   - Линейно нарастающая сила (ramp)
%   - Ступенчатая сила (step)

clear; clc; close all;

%% 1. ПАРАМЕТРЫ МОДЕЛИ
% Индексы оснований: 1 - A, 2 - T, 3 - G, 4 - C

% Момент инерции маятника [кг·м²] (из таблицы 1)
I = [7.61e-44, 4.86e-44, 8.22e-44, 4.11e-44];

% Расстояние от центра масс до оси [м] (из таблицы 1)
R = [5.80e-10, 4.80e-10, 5.70e-10, 4.70e-10];

% Торсионная жесткость [Н·м] (из таблицы 1)
K = [2.35e-18, 1.61e-18, 2.27e-18, 1.54e-18];

% Жесткость водородной связи [Н/м] (из таблицы 1)
k12 = [6.20e-2, 6.20e-2, 9.60e-2, 9.60e-2];

% Коэффициент диссипации [Н·м·с] (из таблицы 1)
beta = [4.25e-34, 2.91e-34, 4.10e-34, 2.79e-34];

% Энергии разрыва водородных связей [Дж]
E_AT = 5.1020e-21;   % AT пара: 5.1020 pN·nm
E_GC = 12.7064e-21;  % GC пара: 12.7064 pN·nm

% Равновесное расстояние между основаниями [м]
h = 3.4e-10;         % 3.4 Å

% Параметр затухания стекинга [м⁻¹]
alpha = 0.704e10;    % 0.704 Å⁻¹ = 0.704e10 м⁻¹

% Жесткости продольной деформации [Н/м] (из раздела 3.1.2)
gamma_bb = 2.14;     % жесткость остова
gamma_st0 = 0.821;   % жесткость стекинга

% Жесткость продольного межцепочечного взаимодействия [Н/м]
k12z = k12;          % принимаем равной k12

% Коэффициент трения для продольной диссипации [Па·м·с] (из таблицы 2)
alpha_fric = [9.34e-12, 7.73e-12, 9.18e-12, 7.57e-12];

%% 2. ПАРАМЕТРЫ СИМУЛЯЦИИ

n_total = 60;        % количество пар оснований

% Параметры CAG-повторов (по желанию)
include_cag = false;  % добавлять CAG тракт
start_cag = 5;      % начало CAG тракта
k_repeats = 15;       % количество повторов (3*k_repeats = 15 пар)

% Параметры области приложения внешнего воздействия
i1 = 25;             % начало области
i2 = 35;             % конец области

% Временные параметры
t_end = 2e-11;       % конечное время [с]
dt = 1e-13;          % максимальный шаг [с] (1e-13)

%% 3. ВЫБОР ТИПА ВОЗДЕЙСТВИЯ
% Доступные типы:
%   'torque'      - торсионный момент (вращение)
%   'constant'    - постоянная продольная сила
%   'sinusoidal'  - синусоидальная продольная сила
%   'pulse'       - импульсная продольная сила
%   'ends'        - растяжение концов цепи
%   'ramp'        - линейно нарастающая сила
%   'step'        - ступенчатая сила (вкл/выкл)

force_type = 'sinusoidal';   % ВЫБЕРИТЕ ТИП ЗДЕСЬ

% Параметры внешнего воздействия
F0 = 8e-12;         % амплитуда силы [Н] (10 pN)

% Дополнительные параметры для разных типов
if strcmp(force_type, 'sinusoidal')
    force_params.freq = 1e11;           % Частота (Гц)
    force_params.duration = 3e-11;      % Длительность синусоиды (с)
elseif strcmp(force_type, 'pulse')
    pulse_start = 1e-12;                % начало импульса [с]
    pulse_duration = 3e-12;             % длительность импульса [с]
elseif strcmp(force_type, 'ramp')
    ramp_start = 0;                     % начало линейного роста [с]
    ramp_end = t_end;                   % конец линейного роста [с]
    F_max = 20e-12;                     % максимальная сила [Н] (20 pN)
elseif strcmp(force_type, 'step')
    step_time = 2e-11;                  % время включения [с]
    step_duration = 2e-11; % длительность ступеньки [с]
elseif strcmp(force_type, 'polymerase')
    polymerase_speed = 0.34e-6;     % 1 нуклеотидов/с (1000 н/с = 0.34e-6)
    polymerase_start = 10;
    polymerase_width = 3;           % размер акт. центра
    oscillation_freq = 2e8;        % частота осцилляций силы
end

% Инициализация векторов внешних сил
M_ext = zeros(n_total, 1);     % крутящий момент
Mz_ext = zeros(n_total, 1);    % продольная сила

%% 4. ФУНКЦИЯ ВЫЧИСЛЕНИЯ ПРОДОЛЬНОЙ СИЛЫ В ЗАВИСИМОСТИ ОТ ВРЕМЕНИ
% Эта функция будет вызываться внутри ode23t через замыкание

switch force_type
    case 'torque'
        % Торсионный момент
        M0 = 8.28e-21;       % амплитуда крутящего момента [Н·м]
        M_ext(i1:i2) = M0;
        fprintf('Тип воздействия: Торсионный момент M0 = %.2f pN·nm\n', M0*1e21);
        fprintf('Область приложения: остатки %d-%d\n', i1, i2);
        
        % Создаем функцию для совместимости
        get_longitudinal_force = @(t) 0;
        
    case 'constant'
        % Постоянная продольная сила
        Mz_ext(i1:i2) = F0;
        fprintf('Тип воздействия: Постоянная продольная сила F0 = %.1f pN\n', F0*1e12);
        fprintf('Область приложения: остатки %d-%d\n', i1, i2);
        get_longitudinal_force = @(t) F0;
        
    case 'sinusoidal'
        % Синусоидальная продольная сила
        fprintf('Тип воздействия: Синусоидальная продольная сила\n');
        fprintf('Амплитуда: %.1f pN, частота: %.2e Гц\n', F0*1e12, force_params.freq);
        fprintf('Длительность: %.1f пс\n', force_params.duration*1e12);
        fprintf('Область приложения: остатки %d-%d\n', i1, i2);
        
        freq = force_params.freq;
        duration = force_params.duration;
    
        % Простое ограничение длительности (резкое включение/выключение)
        get_longitudinal_force = @(t) F0 * (t <= duration) * sin(2*pi*freq * t);
        
    case 'pulse'
        % Импульсная продольная сила
        fprintf('Тип воздействия: Импульсная продольная сила\n');
        fprintf('Амплитуда: %.1f pN, длительность: %.1f пс\n', F0*1e12, pulse_duration*1e12);
        fprintf('Область приложения: остатки %d-%d\n', i1, i2);
        get_longitudinal_force = @(t) F0 * (t >= pulse_start && t <= pulse_start + pulse_duration);
        
    case 'ends'
        % Растяжение концов цепи (противоположные силы на концах)
        fprintf('Тип воздействия: Растяжение концов цепи\n');
        fprintf('Амплитуда: %.1f pN\n', F0*1e12);
        fprintf('Сила приложена к концам (позиции 1 и %d)\n', n_total);
        % Для этого типа сила будет приложена к концам в функции-решателе
        get_longitudinal_force = @(t) F0;
        apply_to_ends = true;
        
    case 'ramp'
        % Линейно нарастающая сила
        fprintf('Тип воздействия: Линейно нарастающая сила\n');
        fprintf('Начальная: 0 pN, конечная: %.1f pN\n', F_max*1e12);
        fprintf('Область приложения: остатки %d-%d\n', i1, i2);
        get_longitudinal_force = @(t) F_max * min(1, max(0, (t - ramp_start)/(ramp_end - ramp_start)));
        
    case 'step'
        % Ступенчатая сила
        fprintf('Тип воздействия: Ступенчатая сила\n');
        fprintf('Амплитуда: %.1f pN, включение: %.1f пс, длительность: %.1f пс\n', ...
                F0*1e12, step_time*1e12, step_duration*1e12);
        fprintf('Область приложения: остатки %d-%d\n', i1, i2);
        get_longitudinal_force = @(t) F0 * (t >= step_time && t <= step_time + step_duration);
    case 'polymerase'
        fprintf('Тип воздействия: Модель полимеразы\n');
        fprintf('Скорость полимеразы: %.1f нукл/с, ширина окна: %d пар\n', ...
                polymerase_speed, polymerase_width);
        
        % Функция возвращает только время (мы будем использовать её только для совместимости)
        get_longitudinal_force = @(t) 0;
        
        % Специальный флаг
        apply_polymerase = true;
end

% Если не торсионный момент, устанавливаем M_ext = 0
if ~strcmp(force_type, 'torque')
    M_ext = zeros(n_total, 1);
end

%% 5. ГЕНЕРАЦИЯ ПОСЛЕДОВАТЕЛЬНОСТИ

fprintf('\nГенерация последовательности...\n');

% Инициализация матрицы последовательности [n x 2]
sequence = zeros(n_total, 2);

% Устанавливаем seed для воспроизводимости
rng(42);

% Генерируем случайную фоновую последовательность
for i = 1:n_total
    pair_type = randi([1,2]);   % случайно выбираем AT или GC
    if pair_type == 1
        sequence(i, 1) = 1;     % A
        sequence(i, 2) = 2;     % T
    else
        sequence(i, 1) = 3;     % G
        sequence(i, 2) = 4;     % C
    end
end

% Добавляем CAG тракт, если нужно
if include_cag && (start_cag + 3*k_repeats - 1 <= n_total)
    fprintf('Добавление CAG повторов: позиции %d-%d\n', start_cag, start_cag+3*k_repeats-1);
    for i = start_cag:start_cag + 3*k_repeats - 1
        triplet_pos = mod(i - start_cag, 3) + 1;
        switch triplet_pos
            case 1 % C
                sequence(i, 1) = 4; sequence(i, 2) = 3;
            case 2 % A
                sequence(i, 1) = 1; sequence(i, 2) = 2;
            case 3 % G
                sequence(i, 1) = 3; sequence(i, 2) = 4;
        end
    end
end

% Статистика последовательности
n_AT = 0; n_GC = 0;
for i = 1:n_total
    if (sequence(i,1)==1 && sequence(i,2)==2) || (sequence(i,1)==2 && sequence(i,2)==1)
        n_AT = n_AT + 1;
    else
        n_GC = n_GC + 1;
    end
end
fprintf('Статистика: AT = %d (%.1f%%), GC = %d (%.1f%%)\n', ...
        n_AT, 100*n_AT/n_total, n_GC, 100*n_GC/n_total);

%% 6. НАЧАЛЬНЫЕ УСЛОВИЯ

% Угловые отклонения: φ1 = 0, φ2 = π (из статьи)
phi1_0 = zeros(n_total, 1);
phi2_0 = pi * ones(n_total, 1);

% Угловые скорости: покой
dphi1_0 = zeros(n_total, 1);
dphi2_0 = zeros(n_total, 1);

% Продольные координаты: равномерное расположение с шагом h
z1_0 = h * (0:n_total-1)';
z2_0 = h * (0:n_total-1)';

% Продольные скорости: покой
dz1_0 = zeros(n_total, 1);
dz2_0 = zeros(n_total, 1);

% Объединенный вектор начальных условий
y0 = [phi1_0; phi2_0; z1_0; z2_0; dphi1_0; dphi2_0; dz1_0; dz2_0];

fprintf('Размерность системы: %d\n', length(y0));

%% 7. ЧИСЛЕННОЕ РЕШЕНИЕ

fprintf('\nЗапуск численного решения...\n');
fprintf('Время моделирования: %.1f пс\n', t_end*1e12);

tspan = [0 t_end];
options = odeset('RelTol', 1e-4, 'AbsTol', 1e-6, 'MaxStep', dt, ...
                 'OutputFcn', @odeplot);  % Индикатор прогресса

tic;

% Создаем функцию для передачи типа воздействия
if strcmp(force_type, 'ends')
   odefun = @(t,y) dna_model_odes_ends(t, y, n_total, sequence, I, R, K, k12, beta, ...
                                        alpha_fric, gamma_bb, gamma_st0, k12z, h, alpha, ...
                                        E_AT, E_GC, M_ext, get_longitudinal_force);

elseif strcmp(force_type, 'polymerase')
    odefun = @(t,y) dna_model_odes_polymerase(t, y, n_total, sequence, I, R, K, k12, beta, ...
                                              alpha_fric, gamma_bb, gamma_st0, k12z, h, alpha, ...
                                              E_AT, E_GC, M_ext, ...
                                              polymerase_start, polymerase_speed, ...
                                              polymerase_width, oscillation_freq, F0);

else
   odefun = @(t,y) dna_model_odes(t, y, n_total, sequence, I, R, K, k12, beta, ...
                                   alpha_fric, gamma_bb, gamma_st0, k12z, h, alpha, ...
                                   E_AT, E_GC, M_ext, get_longitudinal_force, i1, i2);
end

[t, y] = ode15s(odefun, tspan, y0, options);

elapsed = toc;

fprintf('\nРешение завершено за %.2f секунд\n', elapsed);
fprintf('Количество временных точек: %d\n', length(t));

%% 8. ИЗВЛЕЧЕНИЕ РЕЗУЛЬТАТОВ

phi1 = y(:, 1:n_total);           % углы первой цепи
phi2 = y(:, n_total+1:2*n_total); % углы второй цепи
z1 = y(:, 2*n_total+1:3*n_total); % координаты первой цепи
z2 = y(:, 3*n_total+1:4*n_total); % координаты второй цепи

% Смещения относительно начального положения (в пикометрах)
z1_norm = (z1 - z1(1,:)) * 1e12;
z2_norm = (z2 - z2(1,:)) * 1e12;

%% 9. АНАЛИЗ РАЗРЫВОВ

fprintf('\n%s\n', repmat('=', 1, 60));
fprintf('АНАЛИЗ РАЗРЫВОВ СВЯЗЕЙ\n');
fprintf('%s\n', repmat('=', 1, 60));

% Определяем разорванные связи остова
delta_z_final = abs(diff(z1(end,:))) / h < 1.7;
broken_backbone = find(~delta_z_final);

if ~isempty(broken_backbone)
    fprintf('\nРАЗОРВАННЫЕ СВЯЗИ ОСТОВА:\n');
    for i = 1:length(broken_backbone)
        site = broken_backbone(i);
        fprintf('  Между остатками %d и %d\n', site, site+1);
    end
else
    fprintf('\nСвязи остова целы (нет разрывов)\n');
end

% Определяем разорванные водородные связи
% Энергия связи в конце
E_bond_final = zeros(n_total, 1);
for i = 1:n_total
    b1 = sequence(i, 1);
    b2 = sequence(i, 2);
    if (b1 == 1 && b2 == 2) || (b1 == 2 && b2 == 1)
        E_max = E_AT;
    else
        E_max = E_GC;
    end
    E_bond_final(i) = E_max * (1 - cos(phi1(end,i) - phi2(end,i))) / 2;
    if E_bond_final(i) < 0.1 * E_max
        fprintf('Водородная связь разорвана в паре %d (%.1f%% от макс)\n', i, 100*E_bond_final(i)/E_max);
    end
end

%% 10. СОХРАНЕНИЕ РЕЗУЛЬТАТОВ В TXT

fprintf('\nСохранение данных...\n');

% Создаем папку для данных
data_dir = './data';
if ~exist(data_dir, 'dir')
    mkdir(data_dir);
end

% Имя файла с временной меткой и типом воздействия
timestamp = datestr(now, 'yyyymmdd_HHMMSS');
filename = fullfile(data_dir, sprintf('dna_results_%s_%s.txt', force_type, timestamp));

% Открываем файл
fid = fopen(filename, 'w');

% Заголовок с параметрами
fprintf(fid, '%% РЕЗУЛЬТАТЫ МОДЕЛИРОВАНИЯ ДНК\n');
fprintf(fid, '%% Тип воздействия: %s\n', force_type);
if strcmp(force_type, 'constant') || strcmp(force_type, 'sinusoidal') || ...
   strcmp(force_type, 'pulse') || strcmp(force_type, 'ends')
    fprintf(fid, '%% Амплитуда силы: %.2f pN\n', F0*1e12);
elseif strcmp(force_type, 'torque')
    fprintf(fid, '%% Амплитуда момента: %.2f pN·nm\n', M_ext(1)*1e21);
end
fprintf(fid, '%% Время генерации: %s\n', datestr(now));
fprintf(fid, '%% n_total = %d\n', n_total);
fprintf(fid, '%% t_end = %.2e с\n', t_end);
fprintf(fid, '%% Количество временных точек: %d\n', length(t));
fprintf(fid, '%%\n');

% Заголовки столбцов
fprintf(fid, '%% Время (с)\t');
for i = 1:n_total
    fprintf(fid, 'phi1_%d\t', i);
end
for i = 1:n_total
    fprintf(fid, 'phi2_%d\t', i);
end
for i = 1:n_total
    fprintf(fid, 'z1_%d\t', i);
end
for i = 1:n_total
    fprintf(fid, 'z2_%d', i);
    if i < n_total
        fprintf(fid, '\t');
    end
end
fprintf(fid, '\n');

% Записываем данные (каждую 10-ю точку)
step = max(1, floor(length(t)/5000));
for k = 1:step:length(t)
    fprintf(fid, '%.6e\t', t(k));
    for i = 1:n_total
        fprintf(fid, '%.6e\t', phi1(k,i));
    end
    for i = 1:n_total
        fprintf(fid, '%.6e\t', phi2(k,i));
    end
    for i = 1:n_total
        fprintf(fid, '%.6e\t', z1(k,i));
    end
    for i = 1:n_total
        fprintf(fid, '%.6e', z2(k,i));
        if i < n_total
            fprintf(fid, '\t');
        end
    end
    fprintf(fid, '\n');
end

fclose(fid);
fprintf('Данные сохранены: %s\n', filename);

%% 11. ГРАФИКИ
figures_dir = './figures';
if ~exist(figures_dir, 'dir'), mkdir(figures_dir); end

% Определяем величину воздействия для заголовка
if strcmp(force_type, 'torque')
    impact_value = M0 * 1e21;
    impact_units = 'pN·nm';
    impact_name = 'M₀';
else
    impact_value = F0 * 1e12;
    impact_units = 'pN';
    impact_name = 'F₀';
end

max_points_for_plot = 500;
if length(t) > max_points_for_plot
    step_t = floor(length(t)/max_points_for_plot);
    t_plot = t(1:step_t:end);
    phi1_plot = phi1(1:step_t:end, :);
    z1_plot = z1(1:step_t:end, :);
else
    t_plot = t;
    phi1_plot = phi1;
    z1_plot = z1;
end

% Рисунок 1: φ(t)
figure('Position', [100, 100, 1200, 600]);
for i = 1:n_total
    plot3(i*ones(length(t_plot),1), t_plot*1e12, phi1_plot(:,i), 'Color', 'k', 'LineWidth', 0.6);
    hold on;
end
xlabel('i-pendulum'); ylabel('time, ps'); zlabel('\varphi_1^i, rad');
title(sprintf('Torsion deviations, α=%.2f Å⁻¹, %s = %.1f %s', ...
              alpha/1e10, impact_name, impact_value, impact_units));
xlim([1,n_total]); ylim([0,t_end*1e12]); zlim([-1,1]);
grid on; view(45,30);
if include_cag && (start_cag+3*k_repeats-1 <= n_total)
    plot3([start_cag,start_cag],[0,t_end*1e12],[-1,-1],'r--','LineWidth',2);
    plot3([start_cag+3*k_repeats-1,start_cag+3*k_repeats-1],[0,t_end*1e12],[-1,-1],'r--','LineWidth',2);
end
saveas(gcf, fullfile(figures_dir, sprintf('phi_3d_%s_%.0f.png', force_type, impact_value)));

% Рисунок 2: z(t)
figure('Position', [100, 100, 1200, 600]);
z1_norm = (z1_plot - z1_plot(1,:)) * 1e12;
for i = 1:n_total
    plot3(i*ones(length(t_plot),1), t_plot*1e12, z1_norm(:,i), 'Color', 'k', 'LineWidth', 0.6);
    hold on;
end
xlabel('i-pendulum'); ylabel('time, ps'); zlabel('\Delta z_1^i, pm');
title(sprintf('Displacement relative to (z_1^i)^0, α=%.2f Å⁻¹, %s = %.1f %s', ...
              alpha/1e10, impact_name, impact_value, impact_units));
xlim([1,n_total]); ylim([0,t_end*1e12]); grid on; view(45,30);
if include_cag && (start_cag+3*k_repeats-1 <= n_total)
    z_min = min(z1_norm(:));
    plot3([start_cag,start_cag],[0,t_end*1e12],[z_min,z_min],'r--','LineWidth',2);
    plot3([start_cag+3*k_repeats-1,start_cag+3*k_repeats-1],[0,t_end*1e12],[z_min,z_min],'r--','LineWidth',2);
end
saveas(gcf, fullfile(figures_dir, sprintf('z_3d_%s_%.0f.png', force_type, impact_value)));

fprintf('Графики сохранены в папку: %s\n', figures_dir);