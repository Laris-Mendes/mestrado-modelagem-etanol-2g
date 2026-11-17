function Otimizacao_Completa_Bioprocesso_Estatistica()
    clc; clear; close all;
    %Estimativas iniciais e parÃ¢metros otimizados via algoritmo Nelder-Mead
    %para o modelo de Contois e equaÃ§Ãµes de Luedeking-Piret em monocultura de S. cerevisiae
   
    % DADOS EXPERIMENTAIS

    t_exp  = [0; 24; 48; 72; 96];
    X_exp  = [0.83; 1.13; 1.27; 1.48; 1.56];
    S_exp  = [12.2; 10.68; 7.50; 5.12; 2.62];
    P1_exp = [0; 0.95; 2.22; 2.58; 3.09]; % Etanol
    P2_exp = [0; 1.01; 2.23; 2.83; 2.50]; % Xilitol

    Y_exp_matrix = [X_exp, S_exp, P1_exp, P2_exp];
    Y0 = [X_exp(1), S_exp(1), P1_exp(1), P2_exp(1)];
    tspan_sim = linspace(0, 96, 200);
    opcoes = odeset('NonNegative', 1:4);


    % PARAMETROS E ESTIMATIVAS INICIAIS (BASEADOS NOS DADOS)

    mu_max1_base = 0.0177;
    Ks1_base     = 9.2646;
    Y_X1S1_base  = 0.0759;
    Y_P1S1_base  = 0.3230;
    Y_P2S1_base  = 0.2611;
    kc_base      = 0.00905; % Valor inicial para o Kc (reassimilacao)
    
    p0_trad = [mu_max1_base, Ks1_base, Y_X1S1_base, Y_P1S1_base, Y_P2S1_base, kc_base];

    p0_assoc     = [8.8264, 2.7367, kc_base];                 % [alpha1, alpha2, k_c]
    p0_nao_assoc = [0.1349, 0.0366, kc_base];                 % [beta1, beta2, k_c]
    p0_parcial   = [3.9532, 0.2618, 4.2677, 0.1438, kc_base]; % [alpha1, beta1, alpha2, beta2, k_c]

    % =====================================================================
    % 3. OTIMIZACAO (fminsearch)
    % =====================================================================
    opt_fmin = optimset('Display', 'iter', 'MaxIter', 3000, 'MaxFunEvals', 3000);
    
    disp('================================================================');
    disp(' INICIANDO OTIMIZACAO 1: MODELO TRADICIONAL');
    disp('================================================================');
    p_opt_trad = fminsearch(@(p) calcular_erro(p, t_exp, Y_exp_matrix, Y0, [], 0), p0_trad, opt_fmin);
    
    disp(' ');
    disp('================================================================');
    disp(' INICIANDO OTIMIZACAO 2: LUEDEKING-PIRET ASSOCIADO');
    disp('================================================================');
    p_opt_assoc = fminsearch(@(p) calcular_erro(p, t_exp, Y_exp_matrix, Y0, p_opt_trad, 1), p0_assoc, opt_fmin);
    
    disp(' ');
    disp('================================================================');
    disp(' INICIANDO OTIMIZACAO 3: LUEDEKING-PIRET NAO ASSOCIADO');
    disp('================================================================');
    p_opt_nao_assoc = fminsearch(@(p) calcular_erro(p, t_exp, Y_exp_matrix, Y0, p_opt_trad, 2), p0_nao_assoc, opt_fmin);
    
    disp(' ');
    disp('================================================================');
    disp(' INICIANDO OTIMIZACAO 4: LUEDEKING-PIRET PARCIALMENTE ASSOCIADO');
    disp('================================================================');
    p_opt_parcial = fminsearch(@(p) calcular_erro(p, t_exp, Y_exp_matrix, Y0, p_opt_trad, 3), p0_parcial, opt_fmin);

    % EXIBICAO DOS RESULTADOS FINAIS NO CONSOLE (COM ESTATISTICAS)
    % Definindo o n de parametros (k) de cada modelo 
    k_trad = 6; 
    k_assoc = 6; 
    k_nao_assoc = 6; 
    k_parcial = 8;
    
    % Tradicional
    [eX_it, eS_it, eP1_it, eP2_it] = calcular_erros_detalhados(p0_trad, t_exp, Y_exp_matrix, Y0, [], 0);
    [eX_ot, eS_ot, eP1_ot, eP2_ot] = calcular_erros_detalhados(p_opt_trad, t_exp, Y_exp_matrix, Y0, [], 0);
    [R2_trad, AIC_trad] = calcular_metricas(p_opt_trad, t_exp, Y_exp_matrix, Y0, [], 0, k_trad);
    
    % Assoc
    [eX_ia, eS_ia, eP1_ia, eP2_ia] = calcular_erros_detalhados(p0_assoc, t_exp, Y_exp_matrix, Y0, p_opt_trad, 1);
    [eX_oa, eS_oa, eP1_oa, eP2_oa] = calcular_erros_detalhados(p_opt_assoc, t_exp, Y_exp_matrix, Y0, p_opt_trad, 1);
    [R2_assoc, AIC_assoc] = calcular_metricas(p_opt_assoc, t_exp, Y_exp_matrix, Y0, p_opt_trad, 1, k_assoc);
    
    % Nao Assoc
    [eX_in, eS_in, eP1_in, eP2_in] = calcular_erros_detalhados(p0_nao_assoc, t_exp, Y_exp_matrix, Y0, p_opt_trad, 2);
    [eX_on, eS_on, eP1_on, eP2_on] = calcular_erros_detalhados(p_opt_nao_assoc, t_exp, Y_exp_matrix, Y0, p_opt_trad, 2);
    [R2_nao_assoc, AIC_nao_assoc] = calcular_metricas(p_opt_nao_assoc, t_exp, Y_exp_matrix, Y0, p_opt_trad, 2, k_nao_assoc);
    
    % Parcial
    [eX_ip, eS_ip, eP1_ip, eP2_ip] = calcular_erros_detalhados(p0_parcial, t_exp, Y_exp_matrix, Y0, p_opt_trad, 3);
    [eX_op, eS_op, eP1_op, eP2_op] = calcular_erros_detalhados(p_opt_parcial, t_exp, Y_exp_matrix, Y0, p_opt_trad, 3);
    [R2_parcial, AIC_parcial] = calcular_metricas(p_opt_parcial, t_exp, Y_exp_matrix, Y0, p_opt_trad, 3, k_parcial);

    fprintf('\n\n');
    fprintf('=================================================================\n');
    fprintf('                 RESULTADOS FINAIS DA OTIMIZACAO                 \n');
    fprintf('=================================================================\n\n');
    
    fprintf('1. MODELO TRADICIONAL (k = %d)\n', k_trad);
    fprintf('   mu_max : Inic = %8.4f | Otim = %8.4f\n', p0_trad(1), p_opt_trad(1));
    fprintf('   Ks     : Inic = %8.4f | Otim = %8.4f\n', p0_trad(2), p_opt_trad(2));
    fprintf('   Y_X1S1 : Inic = %8.4f | Otim = %8.4f\n', p0_trad(3), p_opt_trad(3));
    fprintf('   Y_P1S1 : Inic = %8.4f | Otim = %8.4f\n', p0_trad(4), p_opt_trad(4));
    fprintf('   Y_P2S1 : Inic = %8.4f | Otim = %8.4f\n', p0_trad(5), p_opt_trad(5));
    fprintf('   k_c    : Inic = %8.4f | Otim = %8.4f\n', p0_trad(6), p_opt_trad(6));
    fprintf('   -> Erros Iniciais  : Cel=%.4f | Sub=%.4f | Etanol=%.4f | Xilitol=%.4f | GLOBAL=%.4f\n', eX_it, eS_it, eP1_it, eP2_it, eX_it+eS_it+eP1_it+eP2_it);
    fprintf('   -> Erros Otimizados: Cel=%.4f | Sub=%.4f | Etanol=%.4f | Xilitol=%.4f | GLOBAL=%.4f\n', eX_ot, eS_ot, eP1_ot, eP2_ot, eX_ot+eS_ot+eP1_ot+eP2_ot);
    fprintf('   -> R2 Ajustado     : %.4f\n', R2_trad);
    fprintf('   -> AICc            : %.2f\n\n', AIC_trad);
    
    fprintf('2. MODELO L-P ASSOCIADO (Etanol e Xilitol) (k = %d)\n', k_assoc);
    fprintf('   Alpha 1 (Et) : Inic = %8.4f | Otim = %8.4f\n', p0_assoc(1), p_opt_assoc(1));
    fprintf('   Alpha 2 (Xi) : Inic = %8.4f | Otim = %8.4f\n', p0_assoc(2), p_opt_assoc(2));
    fprintf('   k_c          : Inic = %8.4f | Otim = %8.4f\n', p0_assoc(3), p_opt_assoc(3));
    fprintf('   -> Erros Iniciais  : Cel=%.4f | Sub=%.4f | Etanol=%.4f | Xilitol=%.4f | GLOBAL=%.4f\n', eX_ia, eS_ia, eP1_ia, eP2_ia, eX_ia+eS_ia+eP1_ia+eP2_ia);
    fprintf('   -> Erros Otimizados: Cel=%.4f | Sub=%.4f | Etanol=%.4f | Xilitol=%.4f | GLOBAL=%.4f\n', eX_oa, eS_oa, eP1_oa, eP2_oa, eX_oa+eS_oa+eP1_oa+eP2_oa);
    fprintf('   -> R2 Ajustado     : %.4f\n', R2_assoc);
    fprintf('   -> AICc            : %.2f\n\n', AIC_assoc);
    
    fprintf('3. MODELO L-P NAO ASSOCIADO (Etanol e Xilitol) (k = %d)\n', k_nao_assoc);
    fprintf('   Beta 1 (Et) : Inic = %8.4f | Otim = %8.4f\n', p0_nao_assoc(1), p_opt_nao_assoc(1));
    fprintf('   Beta 2 (Xi) : Inic = %8.4f | Otim = %8.4f\n', p0_nao_assoc(2), p_opt_nao_assoc(2));
    fprintf('   k_c         : Inic = %8.4f | Otim = %8.4f\n', p0_nao_assoc(3), p_opt_nao_assoc(3));
    fprintf('   -> Erros Iniciais  : Cel=%.4f | Sub=%.4f | Etanol=%.4f | Xilitol=%.4f | GLOBAL=%.4f\n', eX_in, eS_in, eP1_in, eP2_in, eX_in+eS_in+eP1_in+eP2_in);
    fprintf('   -> Erros Otimizados: Cel=%.4f | Sub=%.4f | Etanol=%.4f | Xilitol=%.4f | GLOBAL=%.4f\n', eX_on, eS_on, eP1_on, eP2_on, eX_on+eS_on+eP1_on+eP2_on);
    fprintf('   -> R2 Ajustado     : %.4f\n', R2_nao_assoc);
    fprintf('   -> AICc            : %.2f\n\n', AIC_nao_assoc);
    
    fprintf('4. MODELO L-P PARCIALMENTE ASSOCIADO (k = %d)\n', k_parcial);
    fprintf('   Alpha 1 (Et) : Inic = %8.4f | Otim = %8.4f\n', p0_parcial(1), p_opt_parcial(1));
    fprintf('   Beta 1  (Et) : Inic = %8.4f | Otim = %8.4f\n', p0_parcial(2), p_opt_parcial(2));
    fprintf('   Alpha 2 (Xi) : Inic = %8.4f | Otim = %8.4f\n', p0_parcial(3), p_opt_parcial(3));
    fprintf('   Beta 2  (Xi) : Inic = %8.4f | Otim = %8.4f\n', p0_parcial(4), p_opt_parcial(4));
    fprintf('   k_c          : Inic = %8.4f | Otim = %8.4f\n', p0_parcial(5), p_opt_parcial(5));
    fprintf('   -> Erros Iniciais  : Cel=%.4f | Sub=%.4f | Etanol=%.4f | Xilitol=%.4f | GLOBAL=%.4f\n', eX_ip, eS_ip, eP1_ip, eP2_ip, eX_ip+eS_ip+eP1_ip+eP2_ip);
    fprintf('   -> Erros Otimizados: Cel=%.4f | Sub=%.4f | Etanol=%.4f | Xilitol=%.4f | GLOBAL=%.4f\n', eX_op, eS_op, eP1_op, eP2_op, eX_op+eS_op+eP1_op+eP2_op);
    fprintf('   -> R2 Ajustado     : %.4f\n', R2_parcial);
    fprintf('   -> AICc            : %.2f\n', AIC_parcial);
    fprintf('=================================================================\n\n');


    % SIMULACOES (8 MODELOS)

    [t_sim, Y_trad_exp] = ode45(@(t,Y) modelo_tradicional(t, Y, p0_trad), tspan_sim, Y0, opcoes);
    [t_sim, Y_trad_opt] = ode45(@(t,Y) modelo_tradicional(t, Y, p_opt_trad), tspan_sim, Y0, opcoes);
    
    [t_sim, Y_assoc_exp] = ode45(@(t,Y) modelo_LP(t, Y, p_opt_trad, p0_assoc, 1), tspan_sim, Y0, opcoes);
    [t_sim, Y_nao_assoc_exp] = ode45(@(t,Y) modelo_LP(t, Y, p_opt_trad, p0_nao_assoc, 2), tspan_sim, Y0, opcoes);
    [t_sim, Y_parcial_exp] = ode45(@(t,Y) modelo_LP(t, Y, p_opt_trad, p0_parcial, 3), tspan_sim, Y0, opcoes);
    
    [t_sim, Y_assoc_opt] = ode45(@(t,Y) modelo_LP(t, Y, p_opt_trad, p_opt_assoc, 1), tspan_sim, Y0, opcoes);
    [t_sim, Y_nao_assoc_opt] = ode45(@(t,Y) modelo_LP(t, Y, p_opt_trad, p_opt_nao_assoc, 2), tspan_sim, Y0, opcoes);
    [t_sim, Y_parcial_opt] = ode45(@(t,Y) modelo_LP(t, Y, p_opt_trad, p_opt_parcial, 3), tspan_sim, Y0, opcoes);


   
    figuras_artigo_cerevisiae(t_exp, Y_exp_matrix, t_sim, ...
        Y_trad_exp, Y_trad_opt, Y_assoc_exp, Y_nao_assoc_exp, ...
        Y_parcial_exp, Y_assoc_opt, Y_nao_assoc_opt, Y_parcial_opt);
end


% FUNCOES DE ERRO, EDO E ESTATISTICA


function [R2_adj, AICc] = calcular_metricas(p_otim, t_exp, Y_exp, Y0, p_fixo, tipo, k)
    % simulaÃ§Ã£o apenas nos tempos de amostragem
    if tipo == 0
        [t_dummy, Y_sim] = ode45(@(t,Y) modelo_tradicional(t, Y, p_otim), t_exp, Y0);
    else
        [t_dummy, Y_sim] = ode45(@(t,Y) modelo_LP(t, Y, p_fixo, p_otim, tipo), t_exp, Y0);
    end

    max_Y = max(Y_exp);
    max_Y_matriz = repmat(max_Y, size(Y_exp, 1), 1);
    
    Y_exp_norm = Y_exp ./ max_Y_matriz;
    Y_sim_norm = Y_sim ./ max_Y_matriz;

    % N total de dados experimentais (n = 5 tempos * 4 variaveis = 20)
    n = numel(Y_exp);

    % Soma dos Quadrados dos Erros/Residuos (SQE)
    SQE = sum(sum((Y_exp_norm - Y_sim_norm).^2));

    % Soma dos Quadrados Totais (SQT) - Mede a variancia dos dados reais
    media_Y_norm = mean(Y_exp_norm);
    media_Y_matriz = repmat(media_Y_norm, size(Y_exp_norm, 1), 1);
    SQT = sum(sum((Y_exp_norm - media_Y_matriz).^2));

    % Coeficiente de Determinação (R2) Tradicional e Ajustado
    R2 = 1 - (SQE / SQT);
    R2_adj = 1 - ((1 - R2) * (n - 1) / (n - k - 1));

    % Criterio de Informação de Akaike (AIC) para Mínimos Quadrados
    AIC = n * log(SQE / n) + 2 * k;

    % Correção do AIC para amostras pequenas (AICc)
    AICc = AIC + (2 * k * (k + 1)) / (n - k - 1);
end

function erro_total = calcular_erro(p_otim, t_exp, Y_exp, Y0, p_fixo, tipo)
    if any(p_otim < 0)
        erro_total = 1e6;
        return;
    end
    try
        if tipo == 0
            [t_dummy, Y_sim] = ode45(@(t,Y) modelo_tradicional(t, Y, p_otim), t_exp, Y0);
        else
            [t_dummy, Y_sim] = ode45(@(t,Y) modelo_LP(t, Y, p_fixo, p_otim, tipo), t_exp, Y0);
        end
        e1 = sum(((Y_sim(:,1) - Y_exp(:,1)) ./ max(Y_exp(:,1))).^2);
        e2 = sum(((Y_sim(:,2) - Y_exp(:,2)) ./ max(Y_exp(:,2))).^2);
        e3 = sum(((Y_sim(:,3) - Y_exp(:,3)) ./ max(Y_exp(:,3))).^2);
        e4 = sum(((Y_sim(:,4) - Y_exp(:,4)) ./ max(Y_exp(:,4))).^2);
        erro_total = e1 + e2 + e3 + e4;
    catch
        erro_total = 1e6;
    end
end

function [eX, eS, eP1, eP2] = calcular_erros_detalhados(p_otim, t_exp, Y_exp, Y0, p_fixo, tipo)
    if tipo == 0
        [t_dummy, Y_sim] = ode45(@(t,Y) modelo_tradicional(t, Y, p_otim), t_exp, Y0);
    else
        [t_dummy, Y_sim] = ode45(@(t,Y) modelo_LP(t, Y, p_fixo, p_otim, tipo), t_exp, Y0);
    end
    eX  = sum(((Y_sim(:,1) - Y_exp(:,1)) ./ max(Y_exp(:,1))).^2);
    eS  = sum(((Y_sim(:,2) - Y_exp(:,2)) ./ max(Y_exp(:,2))).^2);
    eP1 = sum(((Y_sim(:,3) - Y_exp(:,3)) ./ max(Y_exp(:,3))).^2);
    eP2 = sum(((Y_sim(:,4) - Y_exp(:,4)) ./ max(Y_exp(:,4))).^2);
end

function dYdt = modelo_tradicional(t, Y, p_trad)
    X = Y(1); S = Y(2); P2 = Y(4);
    k_c = p_trad(6); % Extrai o Kc do vetor
    
    mu = p_trad(1) * (S / (p_trad(2) * X + S + 1e-6));
    
    dXdt  = mu * X;
    dSdt  = -(dXdt / p_trad(3));
    dP1dt = p_trad(4) * (-dSdt);
    dP2dt = p_trad(5) * (-dSdt) - k_c * P2; 
    
    dYdt = [dXdt; dSdt; dP1dt; dP2dt];
end

function dYdt = modelo_LP(t, Y, p_trad, p_lp, tipo)
    X = Y(1); S = Y(2); P2 = Y(4);
    
    % Usa os parametros originais para crescimento
    mu_max = p_trad(1); Ks = p_trad(2); Y_XS = p_trad(3);
    mu = mu_max * (S / (Ks * X + S + 1e-6));
    
    dXdt = mu * X;
    dSdt = -(dXdt / Y_XS);
    
    if tipo == 1 % ASSOCIADO
        a1 = p_lp(1); a2 = p_lp(2); k_c = p_lp(3);
        dP1dt = a1 * dXdt;
        dP2dt = a2 * dXdt - k_c * P2;
        
    elseif tipo == 2 % NAO ASSOCIADO
        b1 = p_lp(1); b2 = p_lp(2); k_c = p_lp(3);
        dP1dt = b1 * X;
        dP2dt = b2 * X - k_c * P2;
        
    elseif tipo == 3 % PARCIALMENTE ASSOCIADO
        a1 = p_lp(1); b1 = p_lp(2);
        a2 = p_lp(3); b2 = p_lp(4); 
        k_c = p_lp(5);
        
        dP1dt = a1 * dXdt + b1 * X;
        dP2dt = a2 * dXdt + b2 * X - k_c * P2;
    end
    dYdt = [dXdt; dSdt; dP1dt; dP2dt];
end

function figuras_artigo_cerevisiae(t_exp, Y_exp, t_sim, ...
    Y_trad_ini, Y_trad_opt, Y_assoc_ini, Y_nao_ini, Y_parcial_ini, ...
    Y_assoc_opt, Y_nao_opt, Y_parcial_opt)



fonte = 'Times New Roman';
fs = 14;
largura = 24; altura = 25; % cm; fonte 14 pt nesta dimensao de exportacao
titulos = {'(a) Biomassa', '(b) Xilulose', '(c) Etanol', '(d) Xilitol'};
grupos = {{Y_trad_ini, Y_trad_opt}, ...
          {Y_assoc_ini, Y_nao_ini, Y_parcial_ini}, ...
          {Y_assoc_opt, Y_nao_opt, Y_parcial_opt}};
nomes = {'01_Tradicional', '02_LP_inicial', '03_LP_otimizado'};
rotulos = {{'Tradicional: inicial', 'Tradicional: otimizado', 'Experimental'}, ...
           {'L-P: associado', 'L-P: não associado', ...
            'L-P: parcialmente associado', 'Experimental'}, ...
           {'L-P: associado', 'L-P: não associado', ...
            'L-P: parcialmente associado', 'Experimental'}};

cores = [0.00 0.30 0.75; 0.00 0.50 0.25; 0.80 0.10 0.10];
cores_trad = cores([1 3], :);
tracos = {'-', '--', '-.'};
tracos_trad = {'--', '-'};

pos = [0.12 0.67 0.35 0.26; 0.61 0.67 0.35 0.26; ...
       0.12 0.24 0.35 0.26; 0.61 0.24 0.35 0.26];


todos = [Y_exp; Y_trad_ini; Y_trad_opt; Y_assoc_ini; Y_nao_ini; ...
         Y_parcial_ini; Y_assoc_opt; Y_nao_opt; Y_parcial_opt];
assert(size(todos, 2) == 4, 'As matrizes devem ter quatro colunas.');
assert(all(isfinite(todos(:))), 'As concentracoes devem ser finitas.');
ymin = min([zeros(1,4); todos], [], 1);
ymax = max(todos, [], 1);
amplitude = ymax - ymin;
amplitude(amplitude == 0) = 1;
ymax = ymax + 0.08 * amplitude;
negativos = ymin < 0;
ymin(negativos) = ymin(negativos) - 0.05 * amplitude(negativos);


raiz = fullfile(pwd, 'Figuras_artigo');
if ~exist(raiz, 'dir'), mkdir(raiz); end
pasta_base = fullfile(raiz, ['Cerevisiae_LP_', datestr(now, 'yyyymmdd_HHMMSS')]);
pasta = pasta_base; contador = 1;
while exist(pasta, 'dir')
    pasta = sprintf('%s_%02d', pasta_base, contador);
    contador = contador + 1;
end
mkdir(pasta);

for g = 1:3
    fig = figure('Name', nomes{g}, 'NumberTitle', 'off', ...
        'Color', 'w', 'Units', 'centimeters', ...
        'Position', [1 1 largura altura], 'Renderer', 'painters', ...
        'InvertHardcopy', 'off', 'PaperUnits', 'centimeters', ...
        'PaperSize', [largura altura], ...
        'PaperPosition', [0 0 largura altura], 'PaperPositionMode', 'manual');
    curvas = grupos{g};
    for i = 1:4
        ax = axes('Parent', fig, 'Units', 'normalized', 'Position', pos(i,:));
        hold(ax, 'on');
        
        set(ax, 'FontName', fonte, 'FontUnits', 'points', 'FontSize', fs, ...
            'FontWeight', 'normal', 'LineWidth', 1, 'Box', 'on', ...
            'TickDir', 'in', 'TickLength', [0.018 0.018], ...
            'XMinorTick', 'on', 'YMinorTick', 'on', ...
            'XGrid', 'off', 'YGrid', 'off', 'XMinorGrid', 'off', ...
            'YMinorGrid', 'off', 'XColor', 'k', 'YColor', 'k', ...
            'Color', 'w', 'Layer', 'top');
        h = cell(1, numel(curvas) + 1);
        for j = 1:numel(curvas)
            if g == 1
                cor = cores_trad(j,:); estilo = tracos_trad{j};
            else
                cor = cores(j,:); estilo = tracos{j};
            end
            h{j} = plot(ax, t_sim, curvas{j}(:,i), ...
                'Color', cor, 'LineStyle', estilo, 'LineWidth', 1.8);
        end
        
        h{end} = plot(ax, t_exp, Y_exp(:,i), 'ks', ...
            'LineStyle', 'none', 'MarkerFaceColor', 'k', ...
            'MarkerSize', 5.5, 'LineWidth', 1);
        set(ax, 'XLim', [min(t_exp) max(t_exp)], ...
            'XTick', t_exp(:)', 'YLim', [ymin(i) ymax(i)]);
        xlabel(ax, 'Tempo (h)', 'FontName', fonte, 'FontSize', fs, ...
            'FontWeight', 'normal', 'Interpreter', 'tex');
        ylabel(ax, 'Concentração (g L^{-1})', ...
            'FontName', fonte, 'FontSize', fs, 'FontWeight', 'normal', ...
            'Interpreter', 'tex');
        title(ax, titulos{i}, 'FontName', fonte, 'FontSize', fs, ...
            'FontWeight', 'normal', 'Interpreter', 'none');
       
        hold(ax, 'off');
    end
    
    lgd = legend([h{:}], rotulos{g}, 'Location', 'southoutside');
    set(lgd, 'FontName', fonte, 'FontUnits', 'points', 'FontSize', fs, ...
        'FontWeight', 'normal', 'Interpreter', 'none', 'Box', 'on', ...
        'Color', 'w', 'Orientation', 'vertical', 'Units', 'normalized');
    drawnow;
    set(ax, 'Position', pos(4,:));
    lp = get(lgd, 'Position');
    lp(1) = (1 - lp(3))/2; lp(2) = 0.015;
    set(lgd, 'Position', lp);
    drawnow;
   
    base = fullfile(pasta, nomes{g});
    print(fig, [base '.pdf'], '-dpdf', '-painters');
    print(fig, [base '.tif'], '-dtiff', '-r600');
    saveas(fig, [base '.fig']);
end
fprintf('\nFiguras exportadas para:\n%s\n', pasta);
end
