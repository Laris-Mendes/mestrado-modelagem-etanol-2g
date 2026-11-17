% Modelo de Cocultura: S. cerevisiae + S. stipitis
% Substratos: Xilulose (S1) e Xilose (S2)
% Produtos: Etanol (P1) e Xilitol (P2)
% Biomassa: X_total = X1 (cerevisiae) + X2 (stipitis)

function Simulacao_Cocultura_Fixo_vs_Fuzzy()
   
    % CONDIÇÕES INICIAIS E PARAMETROS GLOBAIS
   
    % Y0 = [X1_0, X2_0, S1_0, S2_0, P1_0, P2_0]
    Y0 = [0.36, 0.36, 11.30, 41.25, 0.00, 2.25]; 
    tspan = [0 120];
    opcoes = odeset('NonNegative', 1:6);
    
    % --- Parametros Fixos S. cerevisiae (Xilulose) ---
    mu_max1 = 0.2108;
    Ks1_fixo = 9.7820;
    Y_X1S1 = 0.3642; 
    Y_P1S1 = 0.0333; 
    Y_P2S1 = 0.0500; 

    % --- Parametros Fixos S. stipitis (Xilose) ---
    mu_max2 = 0.0527;  
    Ks2_fixo = 1.8654; 
    Y_X2S2 = 0.0863; 
    Y_P1S2 = 0.5100; 
    Y_P2S2 = 0.5000; 
    
    % --- Parametros de Declínio (Morte e Perda de Produtos) ---
    kd = 0.0151;  
    kc1 = 0.0262; 
    kc2 = 0.0407; 


    % DEFINIÇÃO DAS REGRAS FUZZY PARA CADA LEVEDURA

    % Regras Fuzzy S. cerevisiae (S1 - Xilulose)
    sub_baixo1 = [0.0000, 0.0000, 0.6376, 0.7227];
    sub_media1 = [0.6376, 0.7227, 2.7227, 9.9029];
    sub_alta1  = [2.7227, 9.9029, 11.3000, 11.3000];

    mu_max_regras1 = [0.237254, 0.215582, 0.156813]; 
    Ks_regras1     = [9.273290, 10.020715, 10.407814];

    % Regras Fuzzy S. stipitis (S2 - Xilose)
    sub_baixo2 = [0.0000, 0.0000, 0.8327, 12.8159];
    sub_media2 = [0.8327, 12.8159, 14.8159, 38.1680];
    sub_alta2  = [14.8159, 38.1680, 41.2500, 41.2500];

    mu_max_regras2 = [0.049648, 0.054052, 0.054328]; 
    Ks_regras2     = [2.079309, 1.810571, 2.041398];
    
    % SIMULAÇÕES EDOs (OS 4 CENARIOS)
  
    % Base comum para as chamadas da funções
    args_base = {mu_max1, Ks1_fixo, mu_max2, Ks2_fixo, Y_X1S1, Y_P1S1, Y_P2S1, Y_X2S2, Y_P1S2, Y_P2S2, ...
                 sub_baixo1, sub_media1, sub_alta1, mu_max_regras1, Ks_regras1, ...
                 sub_baixo2, sub_media2, sub_alta2, mu_max_regras2, Ks_regras2, kd, kc1, kc2};

    % 0. SIMULAÇÕES FIXA
    [t_fixo, Y_fixo] = ode45(@(t,Y) edo_cocultura(t, Y, 0, args_base{:}), tspan, Y0, opcoes);

    % 1. FUZZY COMPLETO (Ks e mu_max variam)
    [t_fuz_comp, Y_fuz_comp] = ode45(@(t,Y) edo_cocultura(t, Y, 1, args_base{:}), tspan, Y0, opcoes);

    % 2. FUZZY APENAS Ks (mu_max fixo)
    [t_fuz_ks, Y_fuz_ks] = ode45(@(t,Y) edo_cocultura(t, Y, 2, args_base{:}), tspan, Y0, opcoes);

    % 3. FUZZY APENAS mu_max (Ks fixo)
    [t_fuz_mu, Y_fuz_mu] = ode45(@(t,Y) edo_cocultura(t, Y, 3, args_base{:}), tspan, Y0, opcoes);

  
    % DADOS EXPERIMENTAIS REAIS
   
    t_exp = [0, 24, 48, 72, 96, 120];
    S2_exp = [41.25, 35.00, 13.80, 0.62, 1.25, 0.62];  % Xilose
    S1_exp = [11.30, 7.50, 1.80, 1.50, 0.80, 0.37];    % Xilulose
    Xt_exp = [0.72, 2.88, 4.67, 4.56, 2.78, 2.56];     % Biomassa Total
    P2_exp = [2.25, 6.60, 8.45, 8.45, 2.60, 1.20];     % Xilitol
    P1_exp = [0.00, 3.00, 8.90, 10.01, 6.75, 1.125];   % Etanol
    

    fig = desenhar_cocultura( ...
        {t_fixo, t_fuz_comp, t_fuz_ks, t_fuz_mu}, ...
        {Y_fixo, Y_fuz_comp, Y_fuz_ks, Y_fuz_mu}, ...
        t_exp, [Xt_exp', S1_exp', S2_exp', P1_exp', P2_exp']);

    pasta_figuras = criar_pasta_figuras();
    exportar_figura_artigo(fig, pasta_figuras, 'Comparacao_cocultura_fixo_fuzzy');

    % ESTATISTICA (NRMSE - Normalized Root Mean Square Error)
 
    Matriz_Exp = [Xt_exp', S1_exp', S2_exp', P1_exp', P2_exp'];
    
    % Função anonima para calculo do RMSE absoluto
    calc_rmse = @(sim, exp) sqrt(mean((sim - exp).^2, 1));
    
    % Calculo da amplitude (Range) dos dados experimentais (Max - Min)
    range_exp = max(Matriz_Exp, [], 1) - min(Matriz_Exp, [], 1);
    
    % Tratamento matematico para evitar divisão por zero
    range_exp(range_exp == 0) = eps; 
    
    function r_norm = get_nrmse(t_s, Y_s)
        % Interpolação dos dados simulados para os exatos tempos experimentais
        Y_int = interp1(t_s, Y_s, t_exp);
        Mat_Sim = [Y_int(:,1)+Y_int(:,2), Y_int(:,3), Y_int(:,4), Y_int(:,5), Y_int(:,6)];
        
        % RMSE Absoluto (g/L)
        rmse_abs = calc_rmse(Mat_Sim, Matriz_Exp);
        
        % calculo do NRMSE (%)
        r_norm = (rmse_abs ./ range_exp) * 100;
    end

    r_fixo = get_nrmse(t_fixo, Y_fixo);
    r_comp = get_nrmse(t_fuz_comp, Y_fuz_comp);
    r_ks   = get_nrmse(t_fuz_ks, Y_fuz_ks);
    r_mu   = get_nrmse(t_fuz_mu, Y_fuz_mu);
    
    clc;
    fprintf('==============================================================================================\n');
    fprintf('   CÃ?LCULO DE ERRO NORMALIZADO (NRMSE %%) - Baseado na amplitude (Max-Min)\n');
    fprintf('==============================================================================================\n');
    fprintf('Modelo         | Biomassa (X) | Xilulose(S1) | Xilose(S2) | Etanol(P1) | Xilitol(P2) | GLOBAL\n');
    fprintf('----------------------------------------------------------------------------------------------\n');
    fprintf('Fixo           | %11.2f%% | %11.2f%% | %9.2f%% | %9.2f%% | %10.2f%% | %10.2f%%\n', r_fixo, mean(r_fixo));
    fprintf('Fuzzy Completo | %11.2f%% | %11.2f%% | %9.2f%% | %9.2f%% | %10.2f%% | %10.2f%%\n', r_comp, mean(r_comp));
    fprintf('Fuzzy sÃ³ Ks    | %11.2f%% | %11.2f%% | %9.2f%% | %9.2f%% | %10.2f%% | %10.2f%%\n', r_ks, mean(r_ks));
    fprintf('Fuzzy sÃ³ mu_max| %11.2f%% | %11.2f%% | %9.2f%% | %9.2f%% | %10.2f%% | %10.2f%%\n', r_mu, mean(r_mu));
    fprintf('==============================================================================================\n\n');
   
    fprintf('Figuras exportadas para:\n%s\n', pasta_figuras);
end

% FUNÇÃO DAS EDOs (CEREVISIAE E STIPITIS)
function dYdt = edo_cocultura(t, Y, modo_fuzzy, mu_max1_fixo, Ks1_fixo, mu_max2_fixo, Ks2_fixo, ...
    Y_X1S1, Y_P1S1, Y_P2S1, Y_X2S2, Y_P1S2, Y_P2S2, ...
    sub_baixo1, sub_media1, sub_alta1, mu_max_regras1, Ks_regras1, ...
    sub_baixo2, sub_media2, sub_alta2, mu_max_regras2, Ks_regras2, kd, kc1, kc2)
    
    X1 = Y(1); X2 = Y(2); S1 = Y(3); S2 = Y(4); P1 = Y(5); P2 = Y(6);
    
    % Inicia os calculos com os valores fixos
    mu1_calc = mu_max1_fixo; 
    Ks1_calc = Ks1_fixo;
    mu2_calc = mu_max2_fixo; 
    Ks2_calc = Ks2_fixo;
    
    % Lógica Fuzzy
    if modo_fuzzy > 0
        w_norm1 = obter_pesos_fuzzy(S1, sub_baixo1, sub_media1, sub_alta1);
        w_norm2 = obter_pesos_fuzzy(S2, sub_baixo2, sub_media2, sub_alta2);
        
        if modo_fuzzy == 1 || modo_fuzzy == 3 % Altera mu_max (Casos 1 e 3)
            mu1_calc = sum(w_norm1 .* mu_max_regras1);
            mu2_calc = sum(w_norm2 .* mu_max_regras2);
        end
        
        if modo_fuzzy == 1 || modo_fuzzy == 2 % Altera Ks (Casos 1 e 2)
            Ks1_calc = sum(w_norm1 .* Ks_regras1);
            Ks2_calc = sum(w_norm2 .* Ks_regras2);
        end
    end
    
    % Aplicação na Cinética 
    mu1 = (mu1_calc * S1) / (Ks1_calc * X1 + S1 + eps);
    mu2 = (mu2_calc * S2) / (Ks2_calc * X2 + S2 + eps);
    
    % Sistema EDO
    dX1dt = (mu1 * X1) - (kd * X1);
    dX2dt = (mu2 * X2) - (kd * X2);
    
    dS1dt = -((mu1 * X1) / Y_X1S1);
    dS2dt = -((mu2 * X2) / Y_X2S2);
    
    dP1dt = (Y_P1S1 * (-dS1dt)) + (Y_P1S2 * (-dS2dt)) - (kc1 * P1);
    dP2dt = (Y_P2S1 * (-dS1dt)) + (Y_P2S2 * (-dS2dt)) - (kc2 * P2);
    
    dYdt = [dX1dt; dX2dt; dS1dt; dS2dt; dP1dt; dP2dt];
end

% FUNÇÃO DE FUZZIFICAÇÃO
function w_norm = obter_pesos_fuzzy(S, sub_baixo, sub_media, sub_alta)
    mi_baixo = calcular_mi_interno(S, sub_baixo);
    mi_media = calcular_mi_interno(S, sub_media);
    mi_alta  = calcular_mi_interno(S, sub_alta);
    
    pesos = [mi_baixo, mi_media, mi_alta];
    soma_pesos = sum(pesos);
    if soma_pesos == 0
        w_norm = [0, 0, 0];
    else
        w_norm = pesos / soma_pesos;
    end
end

function mi = calcular_mi_interno(S, vetor)
    a = vetor(1); b = vetor(2); c = vetor(3); d = vetor(4);
    if S < a
        mi = 0; 
    elseif S >= a && S < b
        mi = (S - a) / (b - a);
    elseif S >= b && S <= c
        mi = 1; 
    elseif S > c && S <= d
        mi = (d - S) / (d - c); 
    else
        mi = 0; 
    end
    if (c == d && S >= d) || (d == inf && S > c), mi = 1; end
    if (a == b && S <= a) || (a == -inf && S < b), mi = 1; end
end



function fig = desenhar_cocultura(tempos, estados, t_exp, dados_exp)
   
    fig = nova_figura_artigo('Cocultura: comparacao fixo e fuzzy', 26, 29);
    nomes = {'(a) Biomassa total', '(b) Xilulose', '(c) Xilose', ...
             '(d) Etanol', '(e) Xilitol'};
    posicoes = [.12 .74 .35 .20; .61 .74 .35 .20; ...
                .12 .43 .35 .20; .61 .43 .35 .20; .12 .12 .35 .20];
    cores = [0 .30 .75; .80 .10 .10; 0 .50 .25; .49 .18 .56];
    estilos = {'-', '--', ':', '-.'};
    series = cell(1,4);
    for j = 1:4
        
        Y = estados{j};
        series{j} = [Y(:,1)+Y(:,2), Y(:,3:6)];
    end
    for k = 1:5
        ax = axes('Parent', fig, 'Units', 'normalized', 'Position', posicoes(k,:));
        aplicar_estilo_artigo(ax);
        hold(ax, 'on');
        h = cell(1,5);
        valores = dados_exp(:,k);
        for j = 1:4
            
            h{j} = plot(ax, tempos{j}, series{j}(:,k), ...
                'Color', cores(j,:), 'LineStyle', estilos{j}, 'LineWidth', 1.8);
            valores = [valores; series{j}(:,k)];
        end
       
        h{5} = plot(ax, t_exp, dados_exp(:,k), 'ks', 'LineStyle', 'none', ...
            'MarkerFaceColor', 'k', 'MarkerSize', 5.5, 'LineWidth', 1);
        set(ax, 'XLim', [0 120], 'XTick', 0:24:120, ...
            'YLim', limites_concentracao(valores));
        rotular_painel(ax, nomes{k});
        hold(ax, 'off');
    end
   
    lgd = legend([h{:}], {'Modelo fixo', 'Fuzzy completo', ...
        'Fuzzy somente K_s', 'Fuzzy somente \mu_{max}', 'Dados experimentais'}, ...
        'Location', 'southoutside');
    formatar_legenda(lgd);
    drawnow;
    set(ax, 'Position', posicoes(5,:));
    lp = get(lgd, 'Position');
    lp(1) = .785-lp(3)/2;
    lp(2) = .22-lp(4)/2;
    set(lgd, 'Position', lp);
    drawnow;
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

function rotular_painel(ax, titulo)
   
    xlabel(ax, 'Tempo (h)', 'FontName', 'Times New Roman', ...
        'FontSize', 14, 'FontWeight', 'normal');
    ylabel(ax, 'Concentração (g L^{-1})', 'FontName', 'Times New Roman', ...
        'FontSize', 14, 'FontWeight', 'normal', 'Interpreter', 'tex');
    title(ax, titulo, 'FontName', 'Times New Roman', ...
        'FontSize', 14, 'FontWeight', 'normal', 'Interpreter', 'tex');
end

function formatar_legenda(lgd)
   
    set(lgd, 'FontName', 'Times New Roman', 'FontUnits', 'points', ...
        'FontSize', 14, 'FontWeight', 'normal', 'Interpreter', 'tex', ...
        'Box', 'on', 'Color', 'w', 'Units', 'normalized');
end

function limites = limites_concentracao(valores)
  
    assert(all(isfinite(valores)), 'Concentracoes invalidas para plotagem.');
    inferior = min([0; valores]);
    superior = max(valores);
    amplitude = superior - inferior;
    if amplitude == 0, amplitude = 1; end
    if inferior < 0, inferior = inferior - 0.05*amplitude; end
    limites = [inferior, superior + 0.08*amplitude];
end

function pasta = criar_pasta_figuras()
 
    raiz = fullfile(pwd, 'Figuras_artigo');
    if ~exist(raiz, 'dir'), mkdir(raiz); end
    base = fullfile(raiz, ['Cocultura_Fixo_Fuzzy_', datestr(now, 'yyyymmdd_HHMMSS')]);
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
