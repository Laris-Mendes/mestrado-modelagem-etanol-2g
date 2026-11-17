%Larissa Mendes - Mestranda UFG
%Otimziação de Processos 
%Esse scrip calcula a o erro e otimiza os modelos cinéticos de S. stipis
%Considerando modelo associado, não associado e parcialmente 
%Estimativas iniciais e parâmetros otimizados via algoritmo Nelder-Mead
%para o modelo de Contois e equações de Luedeking-Piret em monocultura de S. stipitis

function Otimizacao_Completa_Bioprocesso_S_stipitis()
    clc;
    clear;
    close all;

    % ================================================================
    % DADOS EXPERIMENTAIS — S. stipitis
    % ================================================================

    t_exp  = [0; 24; 48; 72; 96; 120];
    X_exp  = [0.85; 1.00; 1.40; 1.44; 1.50; 1.69];
    S_exp  = [33.33; 31.67; 28.75; 19.65; 10.78; 5.85];
    P1_exp = [0; 0.39; 1.10; 2.40; 3.63; 4.13]; % Etanol
    P2_exp = [0; 0.37; 0.87; 1.58; 1.67; 2.05]; % Xilitol

    Y_exp_matrix = [X_exp, S_exp, P1_exp, P2_exp];

    Y0 = [X_exp(1), S_exp(1), P1_exp(1), P2_exp(1)];

    tspan_sim = linspace(0, 120, 200);

    opcoes = odeset('NonNegative', 1:4);

    % ================================================================
    % PARAMETROS E ESTIMATIVAS INICIAIS
    % ================================================================

    mu_max2_base = 0.0100;
    Ks2_base    = 13.2442;
    Y_X2S2_base = 0.0306;
    Y_P1S2_base = 0.1503;
    Y_P2S2_base = 0.0746;

    p0_trad = [mu_max2_base, Ks2_base, Y_X2S2_base, ...
               Y_P1S2_base, Y_P2S2_base];

    p0_assoc = [2.1821, 1.6572];
    % [alpha1, alpha2]

    p0_nao_assoc = [0.0435, 0.0299];
    % [beta1, beta2]

    p0_parcial = [0.8642, 0.0322, 1.1098, 0.0077];
    % [alpha1, beta1, alpha2, beta2]

    % ================================================================
    % OTIMIZACAO
    % ================================================================

    opt_fmin = optimset( ...
        'Display', 'iter', ...
        'MaxIter', 3000, ...
        'MaxFunEvals', 3000);

    disp('================================================================');
    disp(' INICIANDO OTIMIZACAO 1: MODELO TRADICIONAL (S. stipitis)');
    disp('================================================================');

    p_opt_trad = fminsearch( ...
        @(p) calcular_erro( ...
            p, t_exp, Y_exp_matrix, Y0, [], 0), ...
        p0_trad, opt_fmin);

    disp(' ');
    disp('================================================================');
    disp(' INICIANDO OTIMIZACAO 2: LUEDEKING-PIRET ASSOCIADO');
    disp('================================================================');

    p_opt_assoc = fminsearch( ...
        @(p) calcular_erro( ...
            p, t_exp, Y_exp_matrix, Y0, p_opt_trad, 1), ...
        p0_assoc, opt_fmin);

    disp(' ');
    disp('================================================================');
    disp(' INICIANDO OTIMIZACAO 3: LUEDEKING-PIRET NAO ASSOCIADO');
    disp('================================================================');

    p_opt_nao_assoc = fminsearch( ...
        @(p) calcular_erro( ...
            p, t_exp, Y_exp_matrix, Y0, p_opt_trad, 2), ...
        p0_nao_assoc, opt_fmin);

    disp(' ');
    disp('================================================================');
    disp(' INICIANDO OTIMIZACAO 4: L-P PARCIALMENTE ASSOCIADO');
    disp('================================================================');

    p_opt_parcial = fminsearch( ...
        @(p) calcular_erro( ...
            p, t_exp, Y_exp_matrix, Y0, p_opt_trad, 3), ...
        p0_parcial, opt_fmin);

    % ================================================================
    % RESULTADOS E ESTATISTICAS
    % ================================================================

    k_trad      = 5;
    k_assoc     = 5;
    k_nao_assoc = 5;
    k_parcial   = 7;

    % Modelo tradicional

    [eX_it, eS_it, eP1_it, eP2_it] = calcular_erros_detalhados( ...
        p0_trad, t_exp, Y_exp_matrix, Y0, [], 0);

    [eX_ot, eS_ot, eP1_ot, eP2_ot] = calcular_erros_detalhados( ...
        p_opt_trad, t_exp, Y_exp_matrix, Y0, [], 0);

    [R2_trad, AIC_trad] = calcular_metricas( ...
        p_opt_trad, t_exp, Y_exp_matrix, Y0, [], 0, k_trad);

    % L-P associado

    [eX_ia, eS_ia, eP1_ia, eP2_ia] = calcular_erros_detalhados( ...
        p0_assoc, t_exp, Y_exp_matrix, Y0, p_opt_trad, 1);

    [eX_oa, eS_oa, eP1_oa, eP2_oa] = calcular_erros_detalhados( ...
        p_opt_assoc, t_exp, Y_exp_matrix, Y0, p_opt_trad, 1);

    [R2_assoc, AIC_assoc] = calcular_metricas( ...
        p_opt_assoc, t_exp, Y_exp_matrix, Y0, ...
        p_opt_trad, 1, k_assoc);

    % L-P nao associado

    [eX_in, eS_in, eP1_in, eP2_in] = calcular_erros_detalhados( ...
        p0_nao_assoc, t_exp, Y_exp_matrix, Y0, p_opt_trad, 2);

    [eX_on, eS_on, eP1_on, eP2_on] = calcular_erros_detalhados( ...
        p_opt_nao_assoc, t_exp, Y_exp_matrix, Y0, p_opt_trad, 2);

    [R2_nao_assoc, AIC_nao_assoc] = calcular_metricas( ...
        p_opt_nao_assoc, t_exp, Y_exp_matrix, Y0, ...
        p_opt_trad, 2, k_nao_assoc);

    % L-P parcialmente associado

    [eX_ip, eS_ip, eP1_ip, eP2_ip] = calcular_erros_detalhados( ...
        p0_parcial, t_exp, Y_exp_matrix, Y0, p_opt_trad, 3);

    [eX_op, eS_op, eP1_op, eP2_op] = calcular_erros_detalhados( ...
        p_opt_parcial, t_exp, Y_exp_matrix, Y0, p_opt_trad, 3);

    [R2_parcial, AIC_parcial] = calcular_metricas( ...
        p_opt_parcial, t_exp, Y_exp_matrix, Y0, ...
        p_opt_trad, 3, k_parcial);

    fprintf('\n\n');
    fprintf('=================================================================\n');
    fprintf('       RESULTADOS FINAIS DA OTIMIZACAO — S. stipitis\n');
    fprintf('=================================================================\n\n');

    fprintf('1. MODELO TRADICIONAL (k = %d)\n', k_trad);

    fprintf('   mu_max : Inic = %8.4f | Otim = %8.4f\n', ...
        p0_trad(1), p_opt_trad(1));

    fprintf('   Ks     : Inic = %8.4f | Otim = %8.4f\n', ...
        p0_trad(2), p_opt_trad(2));

    fprintf('   Y_X2S2 : Inic = %8.4f | Otim = %8.4f\n', ...
        p0_trad(3), p_opt_trad(3));

    fprintf('   Y_P1S2 : Inic = %8.4f | Otim = %8.4f\n', ...
        p0_trad(4), p_opt_trad(4));

    fprintf('   Y_P2S2 : Inic = %8.4f | Otim = %8.4f\n', ...
        p0_trad(5), p_opt_trad(5));

    imprimir_erros( ...
        [eX_it, eS_it, eP1_it, eP2_it], ...
        [eX_ot, eS_ot, eP1_ot, eP2_ot], ...
        R2_trad, AIC_trad);

    fprintf('2. MODELO L-P ASSOCIADO (k = %d)\n', k_assoc);

    fprintf('   Alpha 1 (Et): Inic = %8.4f | Otim = %8.4f\n', ...
        p0_assoc(1), p_opt_assoc(1));

    fprintf('   Alpha 2 (Xi): Inic = %8.4f | Otim = %8.4f\n', ...
        p0_assoc(2), p_opt_assoc(2));

    imprimir_erros( ...
        [eX_ia, eS_ia, eP1_ia, eP2_ia], ...
        [eX_oa, eS_oa, eP1_oa, eP2_oa], ...
        R2_assoc, AIC_assoc);

    fprintf('3. MODELO L-P NAO ASSOCIADO (k = %d)\n', k_nao_assoc);

    fprintf('   Beta 1 (Et): Inic = %8.4f | Otim = %8.4f\n', ...
        p0_nao_assoc(1), p_opt_nao_assoc(1));

    fprintf('   Beta 2 (Xi): Inic = %8.4f | Otim = %8.4f\n', ...
        p0_nao_assoc(2), p_opt_nao_assoc(2));

    imprimir_erros( ...
        [eX_in, eS_in, eP1_in, eP2_in], ...
        [eX_on, eS_on, eP1_on, eP2_on], ...
        R2_nao_assoc, AIC_nao_assoc);

    fprintf('4. MODELO L-P PARCIALMENTE ASSOCIADO (k = %d)\n', ...
        k_parcial);

    fprintf('   Alpha 1 (Et): Inic = %8.4f | Otim = %8.4f\n', ...
        p0_parcial(1), p_opt_parcial(1));

    fprintf('   Beta 1  (Et): Inic = %8.4f | Otim = %8.4f\n', ...
        p0_parcial(2), p_opt_parcial(2));

    fprintf('   Alpha 2 (Xi): Inic = %8.4f | Otim = %8.4f\n', ...
        p0_parcial(3), p_opt_parcial(3));

    fprintf('   Beta 2  (Xi): Inic = %8.4f | Otim = %8.4f\n', ...
        p0_parcial(4), p_opt_parcial(4));

    imprimir_erros( ...
        [eX_ip, eS_ip, eP1_ip, eP2_ip], ...
        [eX_op, eS_op, eP1_op, eP2_op], ...
        R2_parcial, AIC_parcial);

    fprintf('=================================================================\n\n');

    % ================================================================
    % SIMULACOES
    % ================================================================

    [t_sim, Y_trad_exp] = ode45( ...
        @(t,Y) modelo_tradicional(t, Y, p0_trad), ...
        tspan_sim, Y0, opcoes);

    [t_sim, Y_trad_opt] = ode45( ...
        @(t,Y) modelo_tradicional(t, Y, p_opt_trad), ...
        tspan_sim, Y0, opcoes);

    [t_sim, Y_assoc_exp] = ode45( ...
        @(t,Y) modelo_LP(t, Y, p_opt_trad, p0_assoc, 1), ...
        tspan_sim, Y0, opcoes);

    [t_sim, Y_nao_assoc_exp] = ode45( ...
        @(t,Y) modelo_LP(t, Y, p_opt_trad, p0_nao_assoc, 2), ...
        tspan_sim, Y0, opcoes);

    [t_sim, Y_parcial_exp] = ode45( ...
        @(t,Y) modelo_LP(t, Y, p_opt_trad, p0_parcial, 3), ...
        tspan_sim, Y0, opcoes);

    [t_sim, Y_assoc_opt] = ode45( ...
        @(t,Y) modelo_LP(t, Y, p_opt_trad, p_opt_assoc, 1), ...
        tspan_sim, Y0, opcoes);

    [t_sim, Y_nao_assoc_opt] = ode45( ...
        @(t,Y) modelo_LP(t, Y, p_opt_trad, p_opt_nao_assoc, 2), ...
        tspan_sim, Y0, opcoes);

    [t_sim, Y_parcial_opt] = ode45( ...
        @(t,Y) modelo_LP(t, Y, p_opt_trad, p_opt_parcial, 3), ...
        tspan_sim, Y0, opcoes);

    % ================================================================
    % FIGURAS PADRONIZADAS 
    % ================================================================

    figuras_artigo_stipitis( ...
        t_exp, Y_exp_matrix, t_sim, ...
        Y_trad_exp, Y_trad_opt, ...
        Y_assoc_exp, Y_nao_assoc_exp, Y_parcial_exp, ...
        Y_assoc_opt, Y_nao_assoc_opt, Y_parcial_opt);
end


% =====================================================================
% EXIBICAO DOS ERROS NO CONSOLE
% =====================================================================

function imprimir_erros(e_ini, e_opt, R2_adj, AICc)

    fprintf(['   -> Erros Iniciais  : Cel=%.4f | Sub=%.4f | ' ...
             'Etanol=%.4f | Xilitol=%.4f | GLOBAL=%.4f\n'], ...
        e_ini(1), e_ini(2), e_ini(3), e_ini(4), sum(e_ini));

    fprintf(['   -> Erros Otimizados: Cel=%.4f | Sub=%.4f | ' ...
             'Etanol=%.4f | Xilitol=%.4f | GLOBAL=%.4f\n'], ...
        e_opt(1), e_opt(2), e_opt(3), e_opt(4), sum(e_opt));

    fprintf('   -> R2 Ajustado     : %.4f\n', R2_adj);
    fprintf('   -> AICc            : %.2f\n\n', AICc);
end


% =====================================================================
% METRICAS ESTATISTICAS
% =====================================================================

function [R2_adj, AICc] = calcular_metricas( ...
    p_otim, t_exp, Y_exp, Y0, p_fixo, tipo, k)

    if tipo == 0
        [t_dummy, Y_sim] = ode45( ...
            @(t,Y) modelo_tradicional(t, Y, p_otim), ...
            t_exp, Y0);
    else
        [t_dummy, Y_sim] = ode45( ...
            @(t,Y) modelo_LP(t, Y, p_fixo, p_otim, tipo), ...
            t_exp, Y0);
    end

    max_Y = max(Y_exp);
    max_Y_matriz = repmat(max_Y, size(Y_exp, 1), 1);

    Y_exp_norm = Y_exp ./ max_Y_matriz;
    Y_sim_norm = Y_sim ./ max_Y_matriz;

    n = numel(Y_exp);

    SQE = sum(sum((Y_exp_norm - Y_sim_norm).^2));

    media_Y_norm = mean(Y_exp_norm);
    media_Y_matriz = repmat( ...
        media_Y_norm, size(Y_exp_norm, 1), 1);

    SQT = sum(sum((Y_exp_norm - media_Y_matriz).^2));

    R2 = 1 - (SQE / SQT);

    R2_adj = 1 - ((1 - R2) * (n - 1) / (n - k - 1));

    AIC = n * log(SQE / n) + 2 * k;

    AICc = AIC + (2 * k * (k + 1)) / (n - k - 1);
end


% =====================================================================
% FUNCAO OBJETIVO
% =====================================================================

function erro_total = calcular_erro( ...
    p_otim, t_exp, Y_exp, Y0, p_fixo, tipo)

    if any(p_otim < 0)
        erro_total = 1e6;
        return;
    end

    try
        if tipo == 0
            [t_dummy, Y_sim] = ode45( ...
                @(t,Y) modelo_tradicional(t, Y, p_otim), ...
                t_exp, Y0);
        else
            [t_dummy, Y_sim] = ode45( ...
                @(t,Y) modelo_LP(t, Y, p_fixo, p_otim, tipo), ...
                t_exp, Y0);
        end

        e1 = sum(((Y_sim(:,1) - Y_exp(:,1)) ...
            ./ max(Y_exp(:,1))).^2);

        e2 = sum(((Y_sim(:,2) - Y_exp(:,2)) ...
            ./ max(Y_exp(:,2))).^2);

        e3 = sum(((Y_sim(:,3) - Y_exp(:,3)) ...
            ./ max(Y_exp(:,3))).^2);

        e4 = sum(((Y_sim(:,4) - Y_exp(:,4)) ...
            ./ max(Y_exp(:,4))).^2);

        erro_total = e1 + e2 + e3 + e4;

    catch
        erro_total = 1e6;
    end
end


% =====================================================================
% ERROS POR VARIAVEL
% =====================================================================

function [eX, eS, eP1, eP2] = calcular_erros_detalhados( ...
    p_otim, t_exp, Y_exp, Y0, p_fixo, tipo)

    if tipo == 0
        [t_dummy, Y_sim] = ode45( ...
            @(t,Y) modelo_tradicional(t, Y, p_otim), ...
            t_exp, Y0);
    else
        [t_dummy, Y_sim] = ode45( ...
            @(t,Y) modelo_LP(t, Y, p_fixo, p_otim, tipo), ...
            t_exp, Y0);
    end

    eX = sum(((Y_sim(:,1) - Y_exp(:,1)) ...
        ./ max(Y_exp(:,1))).^2);

    eS = sum(((Y_sim(:,2) - Y_exp(:,2)) ...
        ./ max(Y_exp(:,2))).^2);

    eP1 = sum(((Y_sim(:,3) - Y_exp(:,3)) ...
        ./ max(Y_exp(:,3))).^2);

    eP2 = sum(((Y_sim(:,4) - Y_exp(:,4)) ...
        ./ max(Y_exp(:,4))).^2);
end


% =====================================================================
% MODELO TRADICIONAL
% =====================================================================

function dYdt = modelo_tradicional(t, Y, p_trad)

    X = Y(1);
    S = Y(2);

    mu = p_trad(1) * ...
        (S / (p_trad(2) * X + S + 1e-6));

    dXdt = mu * X;
    dSdt = -(dXdt / p_trad(3));

    dP1dt = p_trad(4) * (-dSdt);
    dP2dt = p_trad(5) * (-dSdt);

    dYdt = [dXdt; dSdt; dP1dt; dP2dt];
end


% =====================================================================
% MODELO LUEDEKING–PIRET
% =====================================================================

function dYdt = modelo_LP(t, Y, p_trad, p_lp, tipo)

    X = Y(1);
    S = Y(2);

    mu_max = p_trad(1);
    Ks = p_trad(2);
    Y_XS = p_trad(3);

    mu = mu_max * (S / (Ks * X + S + 1e-6));

    dXdt = mu * X;
    dSdt = -(dXdt / Y_XS);

    if tipo == 1

        % ASSOCIADO AO CRESCIMENTO
        a1 = p_lp(1);
        a2 = p_lp(2);

        dP1dt = a1 * dXdt;
        dP2dt = a2 * dXdt;

    elseif tipo == 2

        % NAO ASSOCIADO AO CRESCIMENTO
        b1 = p_lp(1);
        b2 = p_lp(2);

        dP1dt = b1 * X;
        dP2dt = b2 * X;

    elseif tipo == 3

        % PARCIALMENTE ASSOCIADO AO CRESCIMENTO
        a1 = p_lp(1);
        b1 = p_lp(2);

        a2 = p_lp(3);
        b2 = p_lp(4);

        dP1dt = a1 * dXdt + b1 * X;
        dP2dt = a2 * dXdt + b2 * X;
    end

    dYdt = [dXdt; dSdt; dP1dt; dP2dt];
end


% =====================================================================
% FIGURAS 
% =====================================================================

function figuras_artigo_stipitis( ...
    t_exp, Y_exp, t_sim, ...
    Y_trad_ini, Y_trad_opt, ...
    Y_assoc_ini, Y_nao_ini, Y_parcial_ini, ...
    Y_assoc_opt, Y_nao_opt, Y_parcial_opt)

    % ---------------------------------------------------------------
    % CONFIGURACOES VISUAIS
    % ---------------------------------------------------------------

    fonte = 'Times New Roman';
    tamanho_fonte = 14;

    largura = 24; % cm
    altura = 22;  % cm

    espessura_curva = 1.8;
    espessura_eixo = 1.0;
    tamanho_marcador = 5.5;

    exportar = true;

    titulos = { ...
        '(a) Biomassa', ...
        '(b) Substrato', ...
        '(c) Etanol', ...
        '(d) Xilitol'};

    grupos = { ...
        {Y_trad_ini, Y_trad_opt}, ...
        {Y_assoc_ini, Y_nao_ini, Y_parcial_ini}, ...
        {Y_assoc_opt, Y_nao_opt, Y_parcial_opt}};

    nomes_janelas = { ...
        'Tradicional — S. stipitis', ...
        'L-P: parametros iniciais — S. stipitis', ...
        'L-P: parametros otimizados — S. stipitis'};

    nomes_arquivos = { ...
        '01_Tradicional', ...
        '02_LP_inicial', ...
        '03_LP_otimizado'};

    rotulos = { ...
        {'Tradicional: inicial', ...
         'Tradicional: otimizado', ...
         'Experimental'}, ...
        {'L-P: associado', ...
         'L-P: não associado', ...
         'L-P: parcialmente associado', ...
         'Experimental'}, ...
        {'L-P: associado', ...
         'L-P: não associado', ...
         'L-P: parcialmente associado', ...
         'Experimental'}};

    % Azul, verde e vermelho.
    cores = [ ...
        0.00 0.30 0.75; ...
        0.00 0.50 0.25; ...
        0.80 0.10 0.10];

    cores_trad = cores([1 3], :);

    % Tracos constantes para cada modelo nas duas figuras L-P.
    tracos = {'-', '--', '-.'};
    tracos_trad = {'--', '-'};

    % Posicoes normalizadas dos quatro paineis.
    % Espaco inferior reservado para a legenda compartilhada.
    posicoes = [ ...
        0.12 0.64 0.35 0.29; ...
        0.61 0.64 0.35 0.29; ...
        0.12 0.24 0.35 0.29; ...
        0.61 0.24 0.35 0.29];

    % ---------------------------------------------------------------
    % LIMITES COMUNS ENTRE AS FIGURAS
    % ---------------------------------------------------------------

    todos = [ ...
        Y_exp; ...
        Y_trad_ini; ...
        Y_trad_opt; ...
        Y_assoc_ini; ...
        Y_nao_ini; ...
        Y_parcial_ini; ...
        Y_assoc_opt; ...
        Y_nao_opt; ...
        Y_parcial_opt];

    assert(size(todos, 2) == 4, ...
        'As matrizes devem ter quatro colunas.');

    assert(all(isfinite(todos(:))), ...
        'As concentracoes devem ser finitas.');

    ymin = min([zeros(1,4); todos], [], 1);
    ymax = max(todos, [], 1);

    amplitude = ymax - ymin;
    amplitude(amplitude == 0) = 1;

    ymax = ymax + 0.08 * amplitude;

    negativos = ymin < 0;

    ymin(negativos) = ymin(negativos) ...
        - 0.05 * amplitude(negativos);

    % ---------------------------------------------------------------
    % PASTA DE EXPORTACAO
     % ---------------------------------------------------------------

    if exportar

        raiz = fullfile(pwd, 'Figuras_artigo');

        if ~exist(raiz, 'dir')
            mkdir(raiz);
        end

        pasta_base = fullfile( ...
            raiz, datestr(now, 'yyyymmdd_HHMMSS'));

        pasta = pasta_base;
        contador = 1;

        while exist(pasta, 'dir')
            pasta = sprintf('%s_%02d', pasta_base, contador);
            contador = contador + 1;
        end

        mkdir(pasta);
    end

    % ---------------------------------------------------------------
    % CONSTRUCAO DAS TRES FIGURAS
    % ---------------------------------------------------------------

    for g = 1:3

        fig = figure( ...
            'Name', nomes_janelas{g}, ...
            'NumberTitle', 'off', ...
            'Color', 'w', ...
            'Units', 'centimeters', ...
            'Position', [1 1 largura altura], ...
            'Renderer', 'painters', ...
            'InvertHardcopy', 'off', ...
            'PaperUnits', 'centimeters', ...
            'PaperSize', [largura altura], ...
            'PaperPosition', [0 0 largura altura], ...
            'PaperPositionMode', 'manual');

        curvas = grupos{g};

        for i = 1:4

            ax = axes( ...
                'Parent', fig, ...
                'Units', 'normalized', ...
                'Position', posicoes(i,:));

            hold(ax, 'on');

            set(ax, ...
                'FontName', fonte, ...
                'FontUnits', 'points', ...
                'FontSize', tamanho_fonte, ...
                'FontWeight', 'normal', ...
                'LineWidth', espessura_eixo, ...
                'Box', 'on', ...
                'TickDir', 'in', ...
                'TickLength', [0.018 0.018], ...
                'XMinorTick', 'on', ...
                'YMinorTick', 'on', ...
                'XGrid', 'off', ...
                'YGrid', 'off', ...
                'XMinorGrid', 'off', ...
                'YMinorGrid', 'off', ...
                'XColor', 'k', ...
                'YColor', 'k', ...
                'Color', 'w', ...
                'Layer', 'top');

            h = cell(1, numel(curvas) + 1);

            % Curvas simuladas.
            for j = 1:numel(curvas)

                if g == 1
                    cor = cores_trad(j,:);
                    estilo = tracos_trad{j};
                else
                    cor = cores(j,:);
                    estilo = tracos{j};
                end

                h{j} = plot( ...
                    ax, t_sim, curvas{j}(:,i), ...
                    'Color', cor, ...
                    'LineStyle', estilo, ...
                    'LineWidth', espessura_curva);
            end

            
            h{end} = plot( ...
                ax, t_exp, Y_exp(:,i), ...
                'LineStyle', 'none', ...
                'Marker', 's', ...
                'Color', 'k', ...
                'MarkerEdgeColor', 'k', ...
                'MarkerFaceColor', 'k', ...
                'MarkerSize', tamanho_marcador, ...
                'LineWidth', 1);

            set(ax, ...
                'XLim', [min(t_exp) max(t_exp)], ...
                'XTick', t_exp(:)', ...
                'YLim', [ymin(i) ymax(i)]);

            xlabel(ax, 'Tempo (h)', ...
                'FontName', fonte, ...
                'FontUnits', 'points', ...
                'FontSize', tamanho_fonte, ...
                'FontWeight', 'normal', ...
                'Interpreter', 'tex');

            ylabel(ax, 'Concentração (g L^{-1})', ...
                'FontName', fonte, ...
                'FontUnits', 'points', ...
                'FontSize', tamanho_fonte, ...
                'FontWeight', 'normal', ...
                'Interpreter', 'tex');

            title(ax, titulos{i}, ...
                'FontName', fonte, ...
                'FontUnits', 'points', ...
                'FontSize', tamanho_fonte, ...
                'FontWeight', 'normal', ...
                'Interpreter', 'none');

            hold(ax, 'off');
        end

        % -----------------------------------------------------------
        % LEGENDA COMPARTILHADA ABAIXO DOS QUATRO PAINEIS
        % -----------------------------------------------------------

        lgd = legend( ...
            [h{:}], rotulos{g}, ...
            'Location', 'southoutside');

        set(lgd, ...
            'FontName', fonte, ...
            'FontUnits', 'points', ...
            'FontSize', tamanho_fonte, ...
            'FontWeight', 'normal', ...
            'Interpreter', 'none', ...
            'Box', 'on', ...
            'Color', 'w', ...
            'Orientation', 'vertical', ...
            'Units', 'normalized');

        drawnow;

        
        set(ax, 'Position', posicoes(4,:));

        pos_legenda = get(lgd, 'Position');

        pos_legenda(1) = (1 - pos_legenda(3)) / 2;
        pos_legenda(2) = 0.015;

        set(lgd, 'Position', pos_legenda);

        drawnow;

        % -----------------------------------------------------------
        % EXPORTACAO
        % -----------------------------------------------------------

        if exportar

            base = fullfile(pasta, nomes_arquivos{g});

            % PDF vetorial.
            print(fig, [base '.pdf'], '-dpdf', '-painters');

            % TIFF de alta resolucao.
            print(fig, [base '.tif'], '-dtiff', '-r600');

            % Figura editavel no MATLAB.
            saveas(fig, [base '.fig']);
        end
    end

    if exportar
        fprintf('\nFiguras exportadas para:\n%s\n\n', pasta);
    end
end