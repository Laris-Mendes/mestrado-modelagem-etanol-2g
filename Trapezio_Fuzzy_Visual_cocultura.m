% Larissa Mendes - mestranda - UFG 
% Fuzzy_trapezio
% Modelo: Cocultura S. cerevisiae + S. stipitis

function Otimizador_Fuzzy_Visual_cocultura()
    %DADOS EXPERIMENTAIS REAIS
    t_exp  = [0, 24, 48, 72, 96, 120];
    S1_exp = [11.30, 7.50, 1.80, 1.50, 0.80, 0.37];    % Xilulose
    S2_exp = [41.25, 35.00, 13.80, 0.62, 1.25, 0.62];  % Xilose

    %LIMITES DO FUZZY C-MEANS 
    lim_S1 = [1.18020, 5.51280];  % Xilulose [Baixo/Médio, Médio/Alto]
    lim_S2 = [7.32430, 25.99190]; % Xilose   [Baixo/Médio, Médio/Alto]

    % Índices para cálculo do RMSE local - segmentação dos clusters 
    idx_S1_alta  = S1_exp > lim_S1(2);
    idx_S1_media = S1_exp >= lim_S1(1) & S1_exp <= lim_S1(2);
    idx_S1_baixa = S1_exp < lim_S1(1);

    idx_S2_alta  = S2_exp > lim_S2(2);
    idx_S2_media = S2_exp >= lim_S2(1) & S2_exp <= lim_S2(2);
    idx_S2_baixa = S2_exp < lim_S2(1);

    %PARÂMETROS BASE E CONFIGURAÇÕES
    Y0 = [0.36, 0.36, 11.30, 41.25, 0.00, 2.25]; 
    tspan = [0 120]; %tempo de simualação 
    opcoes = odeset('NonNegative', 1:6);
    
    p_base = [0.1838, 7.2425, 0.4981, 0.0431, 0.0500, ... 
              0.0458, 1.4175, 0.0624, 0.5100, 0.5000, ... 
              0.0163, 0.0261, 0.0408];

    var_pct = -0.30:0.05:0.30; 
    num_vars = length(var_pct);


    erro_mu1 = inf(num_vars, 3); erro_ks1 = inf(num_vars, 3);
    erro_mu2 = inf(num_vars, 3); erro_ks2 = inf(num_vars, 3);

  
    for i = 1:num_vars

        % 1. Variando mu_max1
        p_mod = p_base; p_mod(1) = p_base(1) * (1 + var_pct(i));
        [t_sim, Y_sim] = ode45(@(t,Y) edo_cocultura(t, Y, p_mod), tspan, Y0, opcoes);
        Y_int = interp1(t_sim, Y_sim, t_exp);
        erro_mu1(i, 1) = calc_rmse(Y_int(idx_S1_baixa, 3), S1_exp(idx_S1_baixa)');
        erro_mu1(i, 2) = calc_rmse(Y_int(idx_S1_media, 3), S1_exp(idx_S1_media)');
        erro_mu1(i, 3) = calc_rmse(Y_int(idx_S1_alta, 3), S1_exp(idx_S1_alta)');

        % 2. Variando Ks1
        p_mod = p_base; p_mod(2) = p_base(2) * (1 + var_pct(i));
        [t_sim, Y_sim] = ode45(@(t,Y) edo_cocultura(t, Y, p_mod), tspan, Y0, opcoes);
        Y_int = interp1(t_sim, Y_sim, t_exp);
        erro_ks1(i, 1) = calc_rmse(Y_int(idx_S1_baixa, 3), S1_exp(idx_S1_baixa)');
        erro_ks1(i, 2) = calc_rmse(Y_int(idx_S1_media, 3), S1_exp(idx_S1_media)');
        erro_ks1(i, 3) = calc_rmse(Y_int(idx_S1_alta, 3), S1_exp(idx_S1_alta)');

        % 3. Variando mu_max2
        p_mod = p_base; p_mod(6) = p_base(6) * (1 + var_pct(i));
        [t_sim, Y_sim] = ode45(@(t,Y) edo_cocultura(t, Y, p_mod), tspan, Y0, opcoes);
        Y_int = interp1(t_sim, Y_sim, t_exp);
        erro_mu2(i, 1) = calc_rmse(Y_int(idx_S2_baixa, 4), S2_exp(idx_S2_baixa)');
        erro_mu2(i, 2) = calc_rmse(Y_int(idx_S2_media, 4), S2_exp(idx_S2_media)');
        erro_mu2(i, 3) = calc_rmse(Y_int(idx_S2_alta, 4), S2_exp(idx_S2_alta)');

        % 4. Variando Ks2
        p_mod = p_base; p_mod(7) = p_base(7) * (1 + var_pct(i));
        [t_sim, Y_sim] = ode45(@(t,Y) edo_cocultura(t, Y, p_mod), tspan, Y0, opcoes);
        Y_int = interp1(t_sim, Y_sim, t_exp);
        erro_ks2(i, 1) = calc_rmse(Y_int(idx_S2_baixa, 4), S2_exp(idx_S2_baixa)');
        erro_ks2(i, 2) = calc_rmse(Y_int(idx_S2_media, 4), S2_exp(idx_S2_media)');
        erro_ks2(i, 3) = calc_rmse(Y_int(idx_S2_alta, 4), S2_exp(idx_S2_alta)');
    end

   
    p_baixo_s1 = [0.0000, 0.0000, 0.6376, 0.7227];
    p_medio_s1 = [0.6376, 0.7227, 2.7227, 9.9029];
    p_alto_s1  = [2.7227, 9.9029, 11.3000, 11.3000];
    p_baixo_s2 = [0.0000, 0.0000, 0.8327, 12.8159];
    p_medio_s2 = [0.8327, 12.8159, 14.8159, 38.1680];
    p_alto_s2  = [14.8159, 38.1680, 41.2500, 41.2500];
 
    fig_s1 = plot_fuzzy_sets(p_baixo_s1, p_medio_s1, p_alto_s1, 11.30, 'Xilulose');
    fig_s2 = plot_fuzzy_sets(p_baixo_s2, p_medio_s2, p_alto_s2, 41.25, 'Xilose');
   
    pasta_figuras = criar_pasta_figuras();
    exportar_figura_artigo(fig_s1, pasta_figuras, '01_Trapezios_xilulose');
    exportar_figura_artigo(fig_s2, pasta_figuras, '02_Trapezios_xilose');

    

    clc;
    fprintf('======================================================================\n');
    fprintf(' VETORES OTIMIZADOS PARA O MODELO FUZZY (BASEADOS EM FCM E RMSE)\n');
    fprintf('======================================================================\n\n');
    
    fprintf('%% --- Regras S. cerevisiae (Xilulose - S1) ---\n');
    print_vetor('mu_max_regras1', p_base(1), erro_mu1, var_pct);
    print_vetor('Ks_regras1', p_base(2), erro_ks1, var_pct);
    fprintf('\n');

    fprintf('%% --- Regras S. stipitis (Xilose - S2) ---\n');
    print_vetor('mu_max_regras2', p_base(6), erro_mu2, var_pct);
    print_vetor('Ks_regras2', p_base(7), erro_ks2, var_pct);
    fprintf('\n======================================================================\n');
   
    fprintf('Figuras exportadas para:\n%s\n', pasta_figuras);
end 





function print_vetor(nome_vetor, valor_base, matriz_erro, var_pct)
    [dummy_b, idx_b] = min(matriz_erro(:,1)); 
    [dummy_m, idx_m] = min(matriz_erro(:,2)); 
    [dummy_a, idx_a] = min(matriz_erro(:,3));
    
    val_b = valor_base * (1 + var_pct(idx_b)); 
    val_m = valor_base * (1 + var_pct(idx_m)); 
    val_a = valor_base * (1 + var_pct(idx_a));
    
    fprintf('%s = [%.5f, %.5f, %.5f]; %% Base: %.4f | Var: [%+g%%, %+g%%, %+g%%]\n', ...
        nome_vetor, val_b, val_m, val_a, valor_base, var_pct(idx_b)*100, var_pct(idx_m)*100, var_pct(idx_a)*100);
end

function erro = calc_rmse(sim, exp)
    if isempty(exp)
        erro = Inf; 
    else
        erro = sqrt(mean((sim - exp).^2)); 
    end
end

function dYdt = edo_cocultura(t, Y, p)
    X1 = Y(1); X2 = Y(2); S1 = Y(3); S2 = Y(4); P1 = Y(5); P2 = Y(6);
    
    mu_max1 = p(1); Ks1 = p(2); Y_X1S1 = p(3); Y_P1S1 = p(4); Y_P2S1 = p(5);
    mu_max2 = p(6); Ks2 = p(7); Y_X2S2 = p(8); Y_P1S2 = p(9); Y_P2S2 = p(10);
    kd = p(11); kc1 = p(12); kc2 = p(13);
    
    mu1 = (mu_max1 * S1) / (Ks1 * X1 + S1 + eps);
    mu2 = (mu_max2 * S2) / (Ks2 * X2 + S2 + eps);
    
    dX1dt = mu1 * X1 - kd * X1;
    dX2dt = mu2 * X2 - kd * X2;
    dS1dt = -((mu1 * X1) / Y_X1S1);
    dS2dt = -((mu2 * X2) / Y_X2S2);
    dP1dt = (Y_P1S1 * (-dS1dt)) + (Y_P1S2 * (-dS2dt)) - (kc1 * P1);
    dP2dt = (Y_P2S1 * (-dS1dt)) + (Y_P2S2 * (-dS2dt)) - (kc2 * P2);
    
    dYdt = [dX1dt; dX2dt; dS1dt; dS2dt; dP1dt; dP2dt];
end




function fig = plot_fuzzy_sets(p_baixo, p_medio, p_alto, max_val, substrato)
   
    x = unique([0, p_baixo, p_medio, p_alto, max_val]);
    mu_baixo = calc_trapmf(x, p_baixo);
    mu_medio = calc_trapmf(x, p_medio);
    mu_alto = calc_trapmf(x, p_alto);
   
    fig = nova_figura_artigo(['Conjuntos fuzzy: ', substrato], 20, 15);
    pos = [0.14 0.28 0.81 0.61];
    ax = axes('Parent', fig, 'Units', 'normalized', 'Position', pos);
    aplicar_estilo_artigo(ax);
    hold(ax, 'on');
   
    h1 = plot(ax, x, mu_baixo, '-', 'Color', [0.00 0.30 0.75], 'LineWidth', 1.8);
    h2 = plot(ax, x, mu_medio, '--', 'Color', [0.00 0.50 0.25], 'LineWidth', 1.8);
    h3 = plot(ax, x, mu_alto, '-.', 'Color', [0.80 0.10 0.10], 'LineWidth', 1.8);
    set(ax, 'XLim', [0 max_val], 'YLim', [0 1.08], 'YTick', 0:0.2:1);
    if max_val < 15
        set(ax, 'XTick', 0:2:10);
    else
        set(ax, 'XTick', 0:5:40);
    end
   
    xlabel(ax, [substrato, ' (g L^{-1})'], 'FontName', 'Times New Roman', ...
        'FontSize', 14, 'FontWeight', 'normal', 'Interpreter', 'tex');
    ylabel(ax, 'Grau de pertinência', 'FontName', 'Times New Roman', ...
        'FontSize', 14, 'FontWeight', 'normal');
    title(ax, ['Conjuntos fuzzy: ', substrato], 'FontName', 'Times New Roman', ...
        'FontSize', 14, 'FontWeight', 'normal');
    hold(ax, 'off');
  
    lgd = legend([h1 h2 h3], {'Baixo', 'Médio', 'Alto'}, ...
        'Location', 'southoutside', 'Orientation', 'horizontal');
    formatar_legenda(lgd);
    drawnow;
    set(ax, 'Position', pos);
    lp = get(lgd, 'Position');
    lp(1) = (1-lp(3))/2; lp(2) = 0.06;
    set(lgd, 'Position', lp);
    drawnow;
end

function y = calc_trapmf(x, p)
    
    a = p(1); b = p(2); c = p(3); d = p(4);
    y = zeros(size(x));
    
    for i = 1:numel(x)
        if x(i) <= a
            y(i) = 0;
        elseif x(i) >= d
            y(i) = 0;
        elseif x(i) >= b && x(i) <= c
            y(i) = 1;
        elseif x(i) > a && x(i) < b
            y(i) = (x(i) - a) / (b - a);
        elseif x(i) > c && x(i) < d
            y(i) = (d - x(i)) / (d - c);
        end
    end
    
    % Ajuste (Conjunto Baixo)
    if a == b
        for i = 1:numel(x)
            if x(i) <= c
                y(i) = 1;
            elseif x(i) > c && x(i) < d
                y(i) = (d - x(i)) / (d - c);
            else
                y(i) = 0;
            end
        end
    end
    
    % Ajuste (Conjunto Alto)
    if c == d
        for i = 1:numel(x)
            if x(i) >= b
                y(i) = 1;
            elseif x(i) > a && x(i) < b
                y(i) = (x(i) - a) / (b - a);
            else
                y(i) = 0;
            end
        end
    end
end


function fig = nova_figura_artigo(nome, largura, altura)
  
    fig = figure('Name', nome, 'NumberTitle', 'off', 'Color', 'w', ...
        'Units', 'centimeters', 'Position', [1 1 largura altura], ...
        'Renderer', 'painters', 'InvertHardcopy', 'off', ...
        'PaperUnits', 'centimeters', 'PaperSize', [largura altura], ...
        'PaperPosition', [0 0 largura altura], 'PaperPositionMode', 'manual');
end

function aplicar_estilo_artigo(ax)
   
    set(ax, 'FontName', 'Times New Roman', 'FontUnits', 'points', ...
        'FontSize', 14, 'FontWeight', 'normal', 'LineWidth', 1, ...
        'Box', 'on', 'TickDir', 'in', 'TickLength', [0.018 0.018], ...
        'XMinorTick', 'on', 'YMinorTick', 'on', ...
        'XGrid', 'off', 'YGrid', 'off', 'XMinorGrid', 'off', 'YMinorGrid', 'off', ...
        'XColor', 'k', 'YColor', 'k', 'Color', 'w', 'Layer', 'top');
end

function formatar_legenda(lgd)
    
    set(lgd, 'FontName', 'Times New Roman', 'FontUnits', 'points', ...
        'FontSize', 14, 'FontWeight', 'normal', 'Interpreter', 'tex', ...
        'Box', 'on', 'Color', 'w', 'Units', 'normalized');
end

function pasta = criar_pasta_figuras()
   
    raiz = fullfile(pwd, 'Figuras_artigo');
    if ~exist(raiz, 'dir'), mkdir(raiz); end
    base = fullfile(raiz, ['Trapezios_Cocultura_', datestr(now, 'yyyymmdd_HHMMSS')]);
    pasta = base;
    i = 1;
    while exist(pasta, 'dir')
        pasta = sprintf('%s_%02d', base, i);
        i = i+1;
    end
    mkdir(pasta);
end

function exportar_figura_artigo(fig, pasta, nome)
   
    drawnow;
    base = fullfile(pasta, nome);
    print(fig, [base '.pdf'], '-dpdf', '-painters');
    print(fig, [base '.tif'], '-dtiff', '-r600');
    saveas(fig, [base '.fig']);
end
