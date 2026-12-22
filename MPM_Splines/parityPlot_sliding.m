clear all;
close all;



dt_medio_fallback =  1.0e-3;   % i nomi dei file sono in ms

%% --- Parametri fisici (occhio che devono coincidere con slide.m) 
g         = 9.81;
theta_deg = 10.0;             
theta     = theta_deg * pi / 180.0;
x_break   = 20.0;              
x0_cm     =  2.75;             


csv_pattern = 'nc_particles_*.csv';
front_pct   = 95;
front_width = 0.5;

%% sol analit.
a_cm       = g * tan(theta);
t_break_cm = sqrt(2*(x_break - x0_cm) / a_cm);
v_break_cm = a_cm * t_break_cm;

v_ana_cm = @(t) ...
    (t <= t_break_cm) .* (a_cm .* t) + ...
    (t >  t_break_cm) .* v_break_cm;

x_ana_cm = @(t) ...
    (t <= t_break_cm) .* (x0_cm + 0.5*a_cm.*t.^2) + ...
    (t >  t_break_cm) .* (x_break + v_break_cm.*(t - t_break_cm));

fprintf('=== Soluzione analitica (centro di massa) ===\n');
fprintf('a_CdM      = %.4f m/s^2  [= g*tan(%g deg)]\n', a_cm, theta_deg);
fprintf('t_break_cm = %.4f s      [CdM arriva al raccordo]\n', t_break_cm);
fprintf('v_break_cm = %.4f m/s    [velocita'' CdM al raccordo]\n\n', v_break_cm);


times_file = 'times.txt'; % qeusto è il file dei tempi
if isfile(times_file)
    times_data = load(times_file);
    iter_to_t  = containers.Map(times_data(:,1), times_data(:,2));
    use_times  = true;
    fprintf('times.txt trovato: %d snapshot con tempo esatto.\n', size(times_data,1));
else
    use_times  = false;
    warning('times.txt non trovato: uso dt_medio = %.2e s come fallback.', ...
            dt_medio_fallback);
end


files = dir(csv_pattern);
if isempty(files)
    error('Nessun file CSV trovato con pattern: %s', csv_pattern);
end

iter_nums = zeros(length(files), 1);
for k = 1:length(files)
    tok = regexp(files(k).name, '(\d+)', 'tokens');
    if ~isempty(tok)
        iter_nums(k) = str2double(tok{1}{1});
    end
end
[iter_nums, sort_idx] = sort(iter_nums);
files = files(sort_idx);

fprintf('Trovati %d file CSV.\n\n', length(files));


n_files      = length(files);
t_sim        = nan(n_files, 1);
x_cm_sim     = nan(n_files, 1);   % posizione centro di massa
v_cm_sim     = nan(n_files, 1);   % velocita' centro di massa
x_front_sim  = nan(n_files, 1);   % posizione fronte (max x) - diagnostico
v_front_sim  = nan(n_files, 1);   % velocita' fronte (95 pct) - diagnostico

for k = 1:n_files

    % --- tempo ---
    it_k = iter_nums(k);
    if use_times && iter_to_t.isKey(it_k)
        t_sim(k) = iter_to_t(it_k);
    elseif use_times
        warning('Iterazione %d non trovata in times.txt, snapshot saltato.', it_k);
        continue
    else
        t_sim(k) = it_k * dt_medio_fallback;
    end

   
    fname = files(k).name;
    try
        T = readtable(fname);
    catch
        warning('Impossibile leggere %s, salto.', fname);
        continue
    end

    if ~ismember('x', T.Properties.VariableNames)
        error('Colonna x non trovata in %s', fname);
    end
    if ~ismember('vpx', T.Properties.VariableNames)
        error('Colonna vpx non trovata in %s', fname);
    end

    x_all   = T.x;
    vpx_all = T.vpx;


    if ismember('Mp', T.Properties.VariableNames)
        Mp_all      = T.Mp;
        x_cm_sim(k) = sum(Mp_all .* x_all)   / sum(Mp_all);
        v_cm_sim(k) = sum(Mp_all .* vpx_all)  / sum(Mp_all);
    else
        % fallback: media semplice (valida solo se Mp uniforme)
        x_cm_sim(k) = mean(x_all);
        v_cm_sim(k) = mean(vpx_all);
    end

    % --- fronte (diagnostico) ---
    x_front_sim(k) = max(x_all);
    x_pct          = prctile(x_all, front_pct);
    mask_front     = (x_all >= x_pct - front_width);
    if sum(mask_front) > 0
        v_front_sim(k) = mean(vpx_all(mask_front));
    end
end


valid        = ~isnan(t_sim) & ~isnan(x_cm_sim) & ~isnan(v_cm_sim);
t_sim        = t_sim(valid);
x_cm_sim     = x_cm_sim(valid);
v_cm_sim     = v_cm_sim(valid);
x_front_sim  = x_front_sim(valid);
v_front_sim  = v_front_sim(valid);

fprintf('Snapshot validi per il confronto: %d\n', length(t_sim));

v_ana        = v_ana_cm(t_sim);
x_ana        = x_ana_cm(t_sim);

on_slope = (x_cm_sim <= x_break);
on_flat  = (x_cm_sim >  x_break);

fprintf('Snapshot CdM sul pendio: %d  |  Snapshot CdM sul piano: %d\n\n', ...
        sum(on_slope), sum(on_flat));


figure('Name','Posizione CdM nel tempo','NumberTitle','off', ...
       'Position',[100 100 700 450])
t_fine = linspace(0, max(t_sim)*1.05, 1000);
plot(t_fine, x_ana_cm(t_fine), 'k-', 'LineWidth', 2, 'DisplayName','Analitica CdM')
hold on
plot(t_sim(on_slope), x_cm_sim(on_slope), 'bs', 'MarkerSize', 7, ...
     'MarkerFaceColor','b', 'DisplayName','Sim CdM - pendio')
plot(t_sim(on_flat),  x_cm_sim(on_flat),  'r^', 'MarkerSize', 7, ...
     'MarkerFaceColor','r', 'DisplayName','Sim CdM - piano')
% fronte (diagnostico, linea tratteggiata)
plot(t_sim, x_front_sim, 'c--', 'LineWidth', 1, 'DisplayName','Sim fronte (max x)')
xline(t_break_cm, '--k', sprintf('t_{break}=%.2f s', t_break_cm), ...
      'LabelVerticalAlignment','bottom', 'LineWidth', 1.2)
yline(x_break, '--', sprintf('x_{break}=%g m', x_break), ...
      'LabelHorizontalAlignment','right', 'LineWidth', 1.2)
xlabel('Tempo [s]',                'FontSize', 13)
ylabel('Posizione x [m]',          'FontSize', 13)
title('Posizione CdM: simulazione vs analitica', 'FontSize', 14)
legend('Location','northwest', 'FontSize', 11)
grid on; box on


figure('Name','Velocita'' CdM nel tempo','NumberTitle','off', ...
       'Position',[150 150 700 450])
plot(t_fine, v_ana_cm(t_fine), 'k-', 'LineWidth', 2, 'DisplayName','Analitica CdM')
hold on
plot(t_sim(on_slope), v_cm_sim(on_slope), 'bs', 'MarkerSize', 7, ...
     'MarkerFaceColor','b', 'DisplayName','Sim CdM - pendio')
plot(t_sim(on_flat),  v_cm_sim(on_flat),  'r^', 'MarkerSize', 7, ...
     'MarkerFaceColor','r', 'DisplayName','Sim CdM - piano')
% fronte (diagnostico)
plot(t_sim, v_front_sim, 'c--', 'LineWidth', 1, 'DisplayName','Sim fronte (95 pct)')
xline(t_break_cm, '--k', sprintf('t_{break}=%.2f s', t_break_cm), ...
      'LabelVerticalAlignment','bottom', 'LineWidth', 1.2)
xlabel('Tempo [s]',                   'FontSize', 13)
ylabel('Velocita'' v_x [m/s]',        'FontSize', 13)
title('Velocita'' CdM: simulazione vs analitica', 'FontSize', 14)
legend('Location','northwest', 'FontSize', 11)
grid on; box on


figure('Name','Parity plot CdM','NumberTitle','off', ...
       'Position',[200 200 600 550])
hold on

v_all   = [v_cm_sim; v_ana];
v_min   = max(0, min(v_all)*0.9);
v_max   = max(v_all)*1.1;
v_range = [v_min, v_max];

plot(v_range, v_range,      'k-',  'LineWidth', 1.8, 'DisplayName','Parita'' perfetta')
plot(v_range, v_range*1.10, 'k--', 'LineWidth', 0.9, 'DisplayName','±10%')
plot(v_range, v_range*0.90, 'k--', 'LineWidth', 0.9, 'HandleVisibility','off')

if any(on_slope)
    scatter(v_ana(on_slope), v_cm_sim(on_slope), 70, ...
            t_sim(on_slope), 'filled', 's', 'DisplayName', ...
            sprintf('Pendio (%g°)', theta_deg))
end
if any(on_flat)
    scatter(v_ana(on_flat), v_cm_sim(on_flat), 70, ...
            t_sim(on_flat), 'filled', '^', 'DisplayName','Piano')
end

cb = colorbar;
cb.Label.String   = 'Tempo [s]';
cb.Label.FontSize = 12;
colormap(parula)

xlabel('v_{analitica} CdM [m/s]', 'FontSize', 13)
ylabel('v_{simulata}  CdM [m/s]', 'FontSize', 13)
title('Parity plot: v_{CdM} simulata vs analitica', 'FontSize', 14)
legend('Location','northwest', 'FontSize', 11)
axis equal
xlim(v_range); ylim(v_range)
grid on; box on

err_rel = (v_cm_sim - v_ana) ./ (v_ana + 1e-10) * 100;

figure('Name','Errore relativo CdM','NumberTitle','off', ...
       'Position',[250 250 700 420])
if any(on_slope)
    plot(t_sim(on_slope), err_rel(on_slope), 'bs-', 'MarkerSize', 6, ...
         'MarkerFaceColor','b', 'DisplayName','Pendio')
    hold on
end
if any(on_flat)
    hold on
    plot(t_sim(on_flat), err_rel(on_flat), 'r^-', 'MarkerSize', 6, ...
         'MarkerFaceColor','r', 'DisplayName','Piano')
end
yline( 10, '--k', '+10%', 'LineWidth', 1)
yline(-10, '--k', '-10%', 'LineWidth', 1)
yline(  0,  '-k',         'LineWidth', 0.8)
xline(t_break_cm, '--b', sprintf('t_{break}=%.2f s', t_break_cm), 'LineWidth', 1.2)
xlabel('Tempo [s]',           'FontSize', 13)
ylabel('Errore relativo [%]', 'FontSize', 13)
title('Errore relativo CdM: (v_{sim} - v_{ana})/v_{ana}', 'FontSize', 14)
legend('Location','best', 'FontSize', 11)
grid on; box on

fprintf('=== Statistiche errore relativo (centro di massa) ===\n');
if any(on_slope)
    fprintf('Pendio — RMSE: %6.2f %%   bias medio: %+6.2f %%   n=%d snapshot\n', ...
            rms(err_rel(on_slope)), mean(err_rel(on_slope)), sum(on_slope));
else
    fprintf('Pendio — nessun snapshot.\n');
end
if any(on_flat)
    fprintf('Piano  — RMSE: %6.2f %%   bias medio: %+6.2f %%   n=%d snapshot\n', ...
            rms(err_rel(on_flat)),  mean(err_rel(on_flat)),  sum(on_flat));
else
    fprintf('Piano  — nessun snapshot (simulazione troppo corta?).\n');
end
fprintf('Totale — RMSE: %6.2f %%\n', rms(err_rel));