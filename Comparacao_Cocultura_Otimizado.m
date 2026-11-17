%Larissa Mendes - Mestranda UFG
%Otimziação de Processos 
%Esse scrip calcula a o erro e otimiza os modelos cinéticos da cocultura

function Comparacao_Cocultura_Inicial_Otimizado()

    clc;
    close all;

    % =====================================================================
    % DADOS EXPERIMENTAIS
    % =====================================================================

    t_exp  = [0, 24, 48, 72, 96, 120]';

    Xt_exp = [0.72, 2.88, 4.67, 4.56, 2.78, 2.56]';
    S1_exp = [11.30, 7.50, 1.80, 1.50, 0.80, 0.37]';
    S2_exp = [41.25, 35.00, 13.80, 0.62, 1.25, 0.62]';
    P1_exp = [0.00, 3.00, 8.90, 10.01, 6.75, 1.125]';
    P2_exp = [2.25, 6.60, 8.45, 8.45, 2.60, 1.20]';

    % COLUNAS: BIOMASSA TOTAL, XILULOSE, XILOSE, ETANOL E XILITOL.
    dados_exp = [Xt_exp, S1_exp, S2_exp, P1_exp, P2_exp];

    % =====================================================================
    % CONDICOES INICIAIS
    % =====================================================================

    Y0 = [0.36, 0.36, 11.30, 41.25, 0.00, 2.25];

    opcoes_ode = odeset('NonNegative', 1:6);

    tspan = linspace(0, 120, 400);

    % =====================================================================
    % PARAMETROS DO MODELO INICIAL
    % =====================================================================

    % ORDEM:
    % [MU1, KS1, YX1, YP1_SC, YP2_SC, ...
    %  MU2, KS2, YX2, YP1_SS, YP2_SS]

    p_inicial = [ ...
        0.0177, 9.2646, 0.1962, 0.6429, 0.0333, ...
        0.0100, 13.2442, 0.0515, 0.1688, 0.0088];

    % =====================================================================
    % ESTIMATIVA INICIAL E LIMITES DA OTIMIZACAO
    % =====================================================================

     p0_otimizacao = [ ...
        0.0191, 10.2471, 0.0856, 0.3593, 0.5581, ...
        0.0081, 4.7092, 0.0346, 0.1597, 0.0851, ...
        0.0100, 0.0131, 0.0200];

    lb = [ ...
        0.01, 0.1, 0.01, 0.00, 0.00, ...
        0.01, 0.1, 0.01, 0.00, 0.00, ...
        0.00, 0.00, 0.00];

    ub = [ ...
        0.50, 50.0, 0.50, 0.51, 0.50, ...
        0.50, 50.0, 0.50, 0.51, 0.50, ...
        0.20, 0.20, 0.20];


    p0_viavel = min(max(p0_otimizacao, lb), ub);

    fprintf('\nAjustes no ponto de partida da otimizacao:\n');

    for i = 1:length(p0_otimizacao)
        if p0_viavel(i) ~= p0_otimizacao(i)
            fprintf('Parametro %d: %.4f -> %.4f\n', ...
                i, p0_otimizacao(i), p0_viavel(i));
        end
    end

    % =====================================================================
    % OTIMIZACAO DO MODELO COM DECLINIO
    % =====================================================================

    fprintf('\nIniciando otimizacao do modelo com declinio...\n');

    opcoes_otim = optimset( ...
        'Display', 'iter', ...
        'MaxFunEvals', 4000, ...
        'MaxIter', 2000);


    funcao_obj = @(p) calcular_erro_global( ...
        p, t_exp, dados_exp, Y0, opcoes_ode);


    [p_otimo, erro_min, exitflag] = fmincon( ...
        funcao_obj, p0_viavel, ...
        [], [], [], [], lb, ub, [], opcoes_otim);


    if exitflag <= 0
        warning(['O otimizador nao confirmou convergencia. ' ...
                 'Verifique os resultados.']);
    end

    % =====================================================================
    % EXIBICAO DOS PARAMETROS
    % =====================================================================

    NomesParametros = { ...
        'mu1_S_cerevisiae'; ...
        'Ks1_S_cerevisiae'; ...
        'Yx1_S_cerevisiae'; ...
        'Yp1_Etanol_Sc'; ...
        'Yp2_Xilitol_Sc'; ...
        'mu2_S_stipitis'; ...
        'Ks2_S_stipitis'; ...
        'Yx2_S_stipitis'; ...
        'Yp1_Etanol_Ss'; ...
        'Yp2_Xilitol_Ss'; ...
        'kd_MorteCelular'; ...
        'kc1_PerdaEtanol'; ...
        'kc2_PerdaXilitol'};

    % ZEROS REPRESENTAM A AUSENCIA DE DECLINIO NO MODELO INICIAL.
    p_inicial_completo = [p_inicial, 0, 0, 0];

    %TABELA COMPARA O PRIMEIRO MODELO, O CHUTE VIAVEL E O AJUSTE.
    fprintf('\n');
    fprintf('==========================================================================\n');
    fprintf('                    COMPARACAO DOS PARAMETROS\n');
    fprintf('==========================================================================\n');

    fprintf('%-22s | %12s | %12s | %12s\n', ...
        'Parametro', 'Mod. inicial', 'Chute viavel', 'Otimizado');

    fprintf('--------------------------------------------------------------------------\n');

    for i = 1:length(NomesParametros)
        fprintf('%-22s | %12.4f | %12.4f | %12.4f\n', ...
            NomesParametros{i}, ...
            p_inicial_completo(i), ...
            p0_viavel(i), ...
            p_otimo(i));
    end

    fprintf('==========================================================================\n');
    fprintf('Funcao objetivo final: %.6f\n', erro_min);
    fprintf('Status do otimizador (exitflag): %d\n\n', exitflag);

    % =====================================================================
    % SIMULACOES PARA COMPARACAO
    % =====================================================================


    [t_ini, Y_ini] = ode45( ...
        @(t,Y) edo_cocultura_inicial(t, Y, p_inicial), ...
        tspan, Y0, opcoes_ode);

    [t_opt, Y_opt] = ode45( ...
        @(t,Y) edo_cocultura_declinio(t, Y, p_otimo), ...
        tspan, Y0, opcoes_ode);


    dados_ini = [ ...
        Y_ini(:,1) + Y_ini(:,2), ...
        Y_ini(:,3), Y_ini(:,4), Y_ini(:,5), Y_ini(:,6)];

    dados_opt = [ ...
        Y_opt(:,1) + Y_opt(:,2), ...
        Y_opt(:,3), Y_opt(:,4), Y_opt(:,5), Y_opt(:,6)];


    criar_figura_comparativa( ...
        t_exp, dados_exp, t_ini, dados_ini, t_opt, dados_opt);
end


% =========================================================================
% FUNCAO OBJETIVO
% =========================================================================

function erro_total = calcular_erro_global( ...
    p, t_exp, dados_exp, Y0, opcoes_ode)

    try
        [t_sim, Y_sim] = ode45( ...
            @(t,Y) edo_cocultura_declinio(t, Y, p), ...
            [t_exp(1), t_exp(end)], Y0, opcoes_ode);

        %  SE A INTEGRACAO NAO FOR COMPLETA
        if t_sim(end) < t_exp(end)
            erro_total = 1e6;
            return;
        end

        Y_int = interp1(t_sim, Y_sim, t_exp);

        % PREDICOES ORGANIZADAS NA MESMA ORDEM DOS DADOS
        previsto = [ ...
            Y_int(:,1) + Y_int(:,2), ...
            Y_int(:,3), Y_int(:,4), Y_int(:,5), Y_int(:,6)];

        % VERIFICACAO  DE RESULTADOS INVALIDOS
        if any(~isfinite(previsto(:)))
            erro_total = 1e6;
            return;
        end

        % CALCULO - NORMALIZACAO 
        escala = repmat(max(dados_exp, [], 1), size(dados_exp,1), 1);

        residuos = (previsto - dados_exp) ./ escala;

        erro_total = sum(sum(residuos.^2));

    catch
        erro_total = 1e6;
    end
end


% =========================================================================
% MODELO INICIAL — SEM DECLINIO
% =========================================================================

function dYdt = edo_cocultura_inicial(t, Y, p)


    X1 = Y(1);
    X2 = Y(2);
    S1 = Y(3);
    S2 = Y(4);

    mu_max1 = p(1);
    Ks1     = p(2);
    Y_X1S1  = p(3);
    Y_P1S1  = p(4);
    Y_P2S1  = p(5);

    mu_max2 = p(6);
    Ks2     = p(7);
    Y_X2S2  = p(8);
    Y_P1S2  = p(9);
    Y_P2S2  = p(10);

    mu1 = (mu_max1 * S1) / (Ks1 * X1 + S1 + eps);
    mu2 = (mu_max2 * S2) / (Ks2 * X2 + S2 + eps);

    dX1dt = mu1 * X1;
    dX2dt = mu2 * X2;

    dS1dt = -(dX1dt / Y_X1S1);
    dS2dt = -(dX2dt / Y_X2S2);

    dP1dt = Y_P1S1 * (-dS1dt) + Y_P1S2 * (-dS2dt);
    dP2dt = Y_P2S1 * (-dS1dt) + Y_P2S2 * (-dS2dt);

    dYdt = [dX1dt; dX2dt; dS1dt; dS2dt; dP1dt; dP2dt];
end


% =========================================================================
% MODELO OTIMIZADO — COM DECLINIO
% =========================================================================

function dYdt = edo_cocultura_declinio(t, Y, p)


    X1 = Y(1);
    X2 = Y(2);
    S1 = Y(3);
    S2 = Y(4);
    P1 = Y(5);
    P2 = Y(6);

    mu_max1 = p(1);
    Ks1     = p(2);
    Y_X1S1  = p(3);
    Y_P1S1  = p(4);
    Y_P2S1  = p(5);

    mu_max2 = p(6);
    Ks2     = p(7);
    Y_X2S2  = p(8);
    Y_P1S2  = p(9);
    Y_P2S2  = p(10);

    kd  = p(11);
    kc1 = p(12);
    kc2 = p(13);

    mu1 = (mu_max1 * S1) / (Ks1 * X1 + S1 + eps);
    mu2 = (mu_max2 * S2) / (Ks2 * X2 + S2 + eps);

    dX1dt = mu1 * X1 - kd * X1;
    dX2dt = mu2 * X2 - kd * X2;

    dS1dt = -((mu1 * X1) / Y_X1S1);
    dS2dt = -((mu2 * X2) / Y_X2S2);

    dP1dt = Y_P1S1 * (-dS1dt) ...
          + Y_P1S2 * (-dS2dt) ...
          - kc1 * P1;

    dP2dt = Y_P2S1 * (-dS1dt) ...
          + Y_P2S2 * (-dS2dt) ...
          - kc2 * P2;

    dYdt = [dX1dt; dX2dt; dS1dt; dS2dt; dP1dt; dP2dt];
end


% =========================================================================
% FIGURA COMPARATIVA
% =========================================================================

function criar_figura_comparativa( ...
    t_exp, dados_exp, t_ini, dados_ini, t_opt, dados_opt)

    fonte = 'Times New Roman';
    fs = 14;

    % TAMANHO DEFINIDO PARA A EXPORTACAO
    largura = 24; % cm
    altura  = 26; % cm

    % CORES E TRACADOS CONSTANTES EM TODOS OS PAINEIS
    cor_inicial   = [0.00, 0.30, 0.75];
    cor_otimizado = [0.80, 0.10, 0.10];

    titulos = { ...
        '(a) Biomassa total', ...
        '(b) Xilulose', ...
        '(c) Xilose', ...
        '(d) Etanol', ...
        '(e) Xilitol'};

    % POSICOES MANUAIS COM ESPACO PARA ROTULOS EM FONTE 14
    posicoes = [ ...
        0.12, 0.73, 0.35, 0.21; ...
        0.61, 0.73, 0.35, 0.21; ...
        0.12, 0.42, 0.35, 0.21; ...
        0.61, 0.42, 0.35, 0.21; ...
        0.12, 0.11, 0.35, 0.21];

    fig = figure( ...
        'Name', 'Cocultura: modelo inicial e otimizado', ...
        'NumberTitle', 'off', ...
        'Color', 'w', ...
        'Units', 'centimeters', ...
        'Position', [1, 1, largura, altura], ...
        'Renderer', 'painters', ...
        'InvertHardcopy', 'off', ...
        'PaperUnits', 'centimeters', ...
        'PaperSize', [largura, altura], ...
        'PaperPosition', [0, 0, largura, altura], ...
        'PaperPositionMode', 'manual');

    for i = 1:5

        ax = axes( ...
            'Parent', fig, ...
            'Units', 'normalized', ...
            'Position', posicoes(i,:));

        hold(ax, 'on');

        % TIMES NEW ROMAN 14, MOLDURA PRETA E MARCAS PARA DENTRO.
        
        set(ax, ...
            'FontName', fonte, ...
            'FontUnits', 'points', ...
            'FontSize', fs, ...
            'FontWeight', 'normal', ...
            'LineWidth', 1, ...
            'Box', 'on', ...
            'TickDir', 'in', ...
            'TickLength', [0.018, 0.018], ...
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

        % MODELO INICIAL EM AZUL TRACEJADO.
        h_ini = plot(ax, t_ini, dados_ini(:,i), ...
            '--', ...
            'Color', cor_inicial, ...
            'LineWidth', 1.8);

        %  MODELO OTIMIZADO EM VERMELHO CONTINUO.
        h_opt = plot(ax, t_opt, dados_opt(:,i), ...
            '-', ...
            'Color', cor_otimizado, ...
            'LineWidth', 1.8);

        % DADOS EXPERIMENTAIS EM QUADRADOS PRETOS.
        h_exp = plot(ax, t_exp, dados_exp(:,i), ...
            'LineStyle', 'none', ...
            'Marker', 's', ...
            'MarkerSize', 5.5, ...
            'MarkerEdgeColor', 'k', ...
            'MarkerFaceColor', 'k', ...
            'Color', 'k', ...
            'LineWidth', 1);

        % LIMITES INCLUEM AMBOS OS MODELOS E OS DADOS.
        valores = [dados_exp(:,i); dados_ini(:,i); dados_opt(:,i)];

        minimo = min([0; valores]);
        maximo = max(valores);

        amplitude = maximo - minimo;

        if amplitude == 0
            amplitude = 1;
        end

        limite_inferior = minimo;

        if minimo < 0
            limite_inferior = minimo - 0.05 * amplitude;
        end

        limite_superior = maximo + 0.08 * amplitude;

        set(ax, ...
            'XLim', [0, 120], ...
            'XTick', [0, 24, 48, 72, 96, 120], ...
            'YLim', [limite_inferior, limite_superior]);

        % ROTULOS E TITULOS COM A MESMA FONTE E TAMANHO.
        xlabel(ax, 'Tempo (h)', ...
            'FontName', fonte, ...
            'FontUnits', 'points', ...
            'FontSize', fs, ...
            'FontWeight', 'normal');

        ylabel(ax, 'Concentração (g L^{-1})', ...
            'FontName', fonte, ...
            'FontUnits', 'points', ...
            'FontSize', fs, ...
            'FontWeight', 'normal', ...
            'Interpreter', 'tex');

        title(ax, titulos{i}, ...
            'FontName', fonte, ...
            'FontUnits', 'points', ...
            'FontSize', fs, ...
            'FontWeight', 'normal', ...
            'Interpreter', 'none');

        hold(ax, 'off');
    end

    
    lgd = legend( ...
        [h_ini, h_opt, h_exp], ...
        {'Inicial', ...
         'Otimizado', ...
         'Dados experimentais'}, ...
        'Location', 'southoutside');

    set(lgd, ...
        'FontName', fonte, ...
        'FontUnits', 'points', ...
        'FontSize', fs, ...
        'FontWeight', 'normal', ...
        'Interpreter', 'none', ...
        'Orientation', 'vertical', ...
        'Box', 'on', ...
        'Color', 'w', ...
        'Units', 'normalized');

    drawnow;

    
    set(ax, 'Position', posicoes(5,:));

    pos_legenda = get(lgd, 'Position');

    pos_legenda(1) = 0.785 - pos_legenda(3)/2;
    pos_legenda(2) = 0.215 - pos_legenda(4)/2;

    set(lgd, 'Position', pos_legenda);

    drawnow;

    % =====================================================================
    % EXPORTACAO
    % =====================================================================

    % EXPORTACAO 
    raiz = fullfile(pwd, 'Figuras_artigo');

    if ~exist(raiz, 'dir')
        mkdir(raiz);
    end

    pasta_base = fullfile( ...
        raiz, ['Cocultura_', datestr(now, 'yyyymmdd_HHMMSS')]);

    pasta = pasta_base;
    contador = 1;

    while exist(pasta, 'dir')
        pasta = sprintf('%s_%02d', pasta_base, contador);
        contador = contador + 1;
    end

    mkdir(pasta);

    base = fullfile(pasta, 'Comparacao_cocultura_inicial_otimizado');

    print(fig, [base, '.pdf'], '-dpdf', '-painters');
    print(fig, [base, '.tif'], '-dtiff', '-r600');
    saveas(fig, [base, '.fig']);

    fprintf('\nFigura comparativa exportada para:\n%s\n', pasta);
end