% Analise de sensibilidade da cocultura S. cerevisiae + S. stipitis.
function Analise_Sensibilidade_Detalhada()
    % DADOS EXPERIMENTAIS E PARAMETROS PRESERVADOS.
    t_exp  = [0, 24, 48, 72, 96, 120];
    Xt_exp = [0.72, 2.88, 4.67, 4.56, 2.78, 2.56];
    S1_exp = [11.30, 7.50, 1.80, 1.50, 0.80, 0.37];
    S2_exp = [41.25, 35.00, 13.80, 0.62, 1.25, 0.62];
    P1_exp = [0.00, 3.00, 8.90, 10.01, 6.75, 1.125];
    P2_exp = [2.25, 6.60, 8.45, 8.45, 2.60, 1.20];
    Matriz_Exp = [Xt_exp', S1_exp', S2_exp', P1_exp', P2_exp'];
    Y0 = [0.36, 0.36, 11.30, 41.25, 0.00, 2.25];
    tspan = [0 120];
    opcoes = odeset('NonNegative', 1:6);
    p_base = [0.2108, 9.7820, 0.3642, 0.0333, 0.0500, ...
              0.0527, 1.8654, 0.0863, 0.5100, 0.500, ...
              0.0151, 0.0262, 0.0407];
    var_pct = -0.30:0.05:0.30;
    num_vars = length(var_pct);
    rmse_global_mu = zeros(1, num_vars);
    rmse_global_ks = zeros(1, num_vars);

    
    traj_mu = cell(1, num_vars);
    traj_ks = cell(1, num_vars);

    
    for i = 1:num_vars
        p_mod = p_base;
        p_mod(1) = p_base(1) * (1 + var_pct(i));
        p_mod(6) = p_base(6) * (1 + var_pct(i));
        [t_sim, Y_sim] = ode45(@(t,Y) edo_cocultura(t, Y, p_mod), tspan, Y0, opcoes);
        Y_int = interp1(t_sim, Y_sim, t_exp);
        Xt_sim = Y_int(:,1) + Y_int(:,2);
        Matriz_Sim = [Xt_sim, Y_int(:,3), Y_int(:,4), Y_int(:,5), Y_int(:,6)];
        rmse_vars = sqrt(mean((Matriz_Sim - Matriz_Exp).^2, 1));
        rmse_global_mu(i) = mean(rmse_vars);
        
        traj_mu{i} = struct('t', t_sim, 'Y', ...
            [Y_sim(:,1)+Y_sim(:,2), Y_sim(:,3:6)]);
    end


    for i = 1:num_vars
        p_mod = p_base;
        p_mod(2) = p_base(2) * (1 + var_pct(i));
        p_mod(7) = p_base(7) * (1 + var_pct(i));
        [t_sim, Y_sim] = ode45(@(t,Y) edo_cocultura(t, Y, p_mod), tspan, Y0, opcoes);
        Y_int = interp1(t_sim, Y_sim, t_exp);
        Xt_sim = Y_int(:,1) + Y_int(:,2);
        Matriz_Sim = [Xt_sim, Y_int(:,3), Y_int(:,4), Y_int(:,5), Y_int(:,6)];
        rmse_vars = sqrt(mean((Matriz_Sim - Matriz_Exp).^2, 1));
        rmse_global_ks(i) = mean(rmse_vars);
        
        traj_ks{i} = struct('t', t_sim, 'Y', ...
            [Y_sim(:,1)+Y_sim(:,2), Y_sim(:,3:6)]);
    end

 
    fig = desenhar_sensibilidade(traj_mu, traj_ks, var_pct, t_exp, Matriz_Exp);

    pasta = criar_pasta_figuras();
    exportar_figura_artigo(fig, pasta, 'Sensibilidade_cocultura_mu_Ks');
    fprintf('\nFigura exportada para:\n%s\n', pasta);

    [min_rmse_mu, idx_best_mu] = min(rmse_global_mu);
    [min_rmse_ks, idx_best_ks] = min(rmse_global_ks);
    best_pct_mu = var_pct(idx_best_mu);
    best_pct_ks = var_pct(idx_best_ks);


    fprintf('\n==============================================================\n');
    fprintf('   MENOR RMSE GLOBAL ENTRE AS VARIACOES TESTADAS\n');
    fprintf('==============================================================\n\n');
    fprintf('--- VARIACAO CONJUNTA DE mu_max1 E mu_max2 ---\n');
    fprintf('Melhor variacao percentual : %+g%%\n', best_pct_mu * 100);
    fprintf('RMSE Global minimo atingido: %.4f\n', min_rmse_mu);
    fprintf('-> mu_max1 (S. cerevisiae): %.5f\n', p_base(1) * (1 + best_pct_mu));
    fprintf('-> mu_max2 (S. stipitis)  : %.5f\n\n', p_base(6) * (1 + best_pct_mu));
    fprintf('--- VARIACAO CONJUNTA DE Ks1 E Ks2 ---\n');
    fprintf('Melhor variacao percentual : %+g%%\n', best_pct_ks * 100);
    fprintf('RMSE Global minimo atingido: %.4f\n', min_rmse_ks);
    fprintf('-> Ks1 (S. cerevisiae)    : %.5f\n', p_base(2) * (1 + best_pct_ks));
    fprintf('-> Ks2 (S. stipitis)      : %.5f\n', p_base(7) * (1 + best_pct_ks));
    fprintf('==============================================================\n\n');
end

% EDO DA COCULTURA: EQUACOES 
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



function fig = desenhar_sensibilidade(traj_mu, traj_ks, variacoes, t_exp, Y_exp)
   
    fig = nova_figura_artigo('Cocultura: sensibilidade de mu_max e Ks', 26, 44);
    nomes = {'Biomassa total', 'Xilulose', 'Xilose', 'Etanol', 'Xilitol'};
    parametros = {'\mu_{max}', 'K_s'};
    trajetorias = {traj_mu, traj_ks};
    cores = jet(length(variacoes));
    colormap(cores);
    indice_base = find(abs(variacoes) < 1e-12, 1);
    assert(~isempty(indice_base), 'Deve existir uma variacao igual a zero.');
   
    cores(indice_base,:) = [0 0 0];
    colormap(cores);
    letras = 'abcdefghij';
    x = [0.105, 0.535];

    y = [0.830, 0.645, 0.460, 0.275, 0.090];

    for k = 1:5
       
        valores = Y_exp(:,k);
        for i = 1:length(variacoes)
            valores = [valores; traj_mu{i}.Y(:,k); traj_ks{i}.Y(:,k)];
        end
        limites = limites_concentracao(valores);
        for coluna = 1:2
           
            pos = [x(coluna), y(k), 0.30, 0.110];
            ax = axes('Parent', fig, 'Units', 'normalized', 'Position', pos);
            aplicar_estilo_artigo(ax);
            hold(ax, 'on');
            trajetoria = trajetorias{coluna};
            for i = 1:length(variacoes)
                if i == indice_base
                    continue;
                end
               
                if variacoes(i) < 0
                    estilo = '--';
                else
                    estilo = '-';
                end
                plot(ax, trajetoria{i}.t, trajetoria{i}.Y(:,k), ...
                    'Color', cores(i,:), 'LineStyle', estilo, 'LineWidth', 1.3);
            end
          
            hb = plot(ax, trajetoria{indice_base}.t, ...
                trajetoria{indice_base}.Y(:,k), 'k-', 'LineWidth', 2.0);
            he = plot(ax, t_exp, Y_exp(:,k), 'ks', 'LineStyle', 'none', ...
                'MarkerFaceColor', 'k', 'MarkerSize', 5, 'LineWidth', 1);
            set(ax, 'XLim', [t_exp(1), t_exp(end)], ...
                'XTick', t_exp(:)', 'YLim', limites);
          
            caxis(ax, [100*min(variacoes)-2.5, 100*max(variacoes)+2.5]);
            rotular_painel(ax, ...
                sprintf('(%c) %s: %s', letras(2*k-2+coluna), nomes{k}, parametros{coluna}));
            hold(ax, 'off');
        end
    end

   
    cb = colorbar('peer', ax);
    set(ax, 'Position', pos);
    set(cb, 'Units', 'normalized', 'Position', [0.895, 0.090, 0.018, 0.850], ...
        'FontName', 'Times New Roman', 'FontSize', 14, ...
        'YTick', [-30, -20, -10, 0, 10, 20, 30], ...
        'YTickLabel', {'-30', '-20', '-10', '0', '+10', '+20', '+30'});
    ylabel(cb, 'Variação (%)', 'FontName', 'Times New Roman', 'FontSize', 14);

 
    lgd = legend([hb, he], {'Modelo base (0%)', 'Dados experimentais'}, ...
        'Location', 'southoutside');
    formatar_legenda(lgd);
    set(lgd, 'Orientation', 'horizontal');
    drawnow;
    set(ax, 'Position', pos);
    lp = get(lgd, 'Position');
    lp(1) = (1-lp(3))/2;
    lp(2) = 0.025;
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
    base = fullfile(raiz, ['Sensibilidade_Cocultura_', datestr(now, 'yyyymmdd_HHMMSS')]);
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
