% Conjuntos fuzzy trapezoidais: S. cerevisiae + xilulose.
function Fuzzy_S_Cerevisiae()

    X_matriz = [0, 0.83; 24, 1.13; 48, 1.27; 72, 1.48; 96, 1.56];
    S_matriz = [0, 12.20; 24, 10.68; 48, 7.50; 72, 5.12; 96, 2.62];
    tempos = S_matriz(:,1);
    S_vals = S_matriz(:,2);
    X_vals = X_matriz(:,2);
    n_pontos = length(tempos);

    sub_baixo = [0 0 2.9300 5.8604];
    sub_media = [2.9300 5.8604 7.8604 11.4505];
    sub_alta  = [7.8604 11.4505 12.2 12.2];
    mu_max_regras = [0.012339, 0.015045, 0.0177];
    Ks_regras = [12.04398, 11.58075, 9.2646];
    Ks_fixo = 9.2646;

    mi_max_previsto = zeros(n_pontos,1);
    Ks_previsto = zeros(n_pontos,1);
    taxa_crescimento_contois = zeros(n_pontos,1);
    taxa_crescimento_contois_Ks_fixo = zeros(n_pontos,1);
    fprintf('\n==============================================================================================================================\n');
    fprintf(' Tempo (h) | S (g/L) | X (g/L) |  Ks Fuzzy  | mi_max Fuzzy | mi_c (Contois) | mi_c (Ks fixo) \n');
    fprintf('==============================================================================================================================\n');
    for i = 1:n_pontos
        S = S_vals(i);
        X = X_vals(i);
        t = tempos(i);
        mi_baixo = calcular_mi(S, sub_baixo);
        mi_media = calcular_mi(S, sub_media);
        mi_alta = calcular_mi(S, sub_alta);
        pesos = [mi_baixo, mi_media, mi_alta];
        w_norm = calcular_wi_norm(pesos);
        Ks_fuzzy = sum(w_norm .* Ks_regras);
        mu_max_fuzzy = sum(w_norm .* mu_max_regras);
        Ks_previsto(i) = Ks_fuzzy;
        mi_max_previsto(i) = mu_max_fuzzy;
        taxa_crescimento_contois(i) = (mu_max_fuzzy * S) / (Ks_fuzzy * X + S);
        taxa_crescimento_contois_Ks_fixo(i) = (mu_max_fuzzy * S) / (Ks_fixo * X + S);
        fprintf(' %9.2f | %7.2f | %7.2f | %10.4f | %12.4f | %13.4f | %13.4f \n', ...
            t, S, X, Ks_previsto(i), mi_max_previsto(i), ...
            taxa_crescimento_contois(i), taxa_crescimento_contois_Ks_fixo(i));
    end
    fprintf('==================================================================================================================\n');

 
    s_eixo = unique([0, sub_baixo, sub_media, sub_alta, 12.2]);
    pertinencia_baixo = arrayfun(@(s) calcular_mi(s, sub_baixo), s_eixo);
    pertinencia_media = arrayfun(@(s) calcular_mi(s, sub_media), s_eixo);
    pertinencia_alta = arrayfun(@(s) calcular_mi(s, sub_alta), s_eixo);

 
    fonte = 'Times New Roman';
    fs = 14;
    largura = 20;
    altura = 15;
    fig = figure('Name', 'Conjuntos fuzzy: xilulose - S. cerevisiae', ...
        'NumberTitle', 'off', 'Color', 'w', 'Units', 'centimeters', ...
        'Position', [2 2 largura altura], 'Renderer', 'painters', ...
        'InvertHardcopy', 'off', 'PaperUnits', 'centimeters', ...
        'PaperSize', [largura altura], 'PaperPosition', [0 0 largura altura], ...
        'PaperPositionMode', 'manual');
    pos = [0.14 0.28 0.81 0.61];
    ax = axes('Parent', fig, 'Units', 'normalized', 'Position', pos);
 
    set(ax, 'FontName', fonte, 'FontUnits', 'points', 'FontSize', fs, ...
        'FontWeight', 'normal', 'Color', 'w', 'XColor', 'k', 'YColor', 'k', ...
        'Box', 'on', 'LineWidth', 1, 'TickDir', 'in', ...
        'XMinorTick', 'on', 'YMinorTick', 'on', ...
        'XGrid', 'off', 'YGrid', 'off', 'XMinorGrid', 'off', 'YMinorGrid', 'off');
    hold(ax, 'on');
  
    h1 = plot(ax, s_eixo, pertinencia_baixo, '-', ...
        'Color', [0.00 0.30 0.75], 'LineWidth', 1.8);
    h2 = plot(ax, s_eixo, pertinencia_media, '--', ...
        'Color', [0.00 0.50 0.25], 'LineWidth', 1.8);
    h3 = plot(ax, s_eixo, pertinencia_alta, '-.', ...
        'Color', [0.80 0.10 0.10], 'LineWidth', 1.8);
   
    set(ax, 'XLim', [0 12.2], 'YLim', [0 1.08], ...
        'XTick', 0:2:12, 'YTick', 0:0.2:1);
    xlabel(ax, 'Xilulose (g L^{-1})', 'FontName', fonte, ...
        'FontSize', fs, 'FontWeight', 'normal', 'Interpreter', 'tex');
    ylabel(ax, 'Grau de pertinência', 'FontName', fonte, ...
        'FontSize', fs, 'FontWeight', 'normal');
    title(ax, 'Conjuntos fuzzy para a xilulose', 'FontName', fonte, ...
        'FontSize', fs, 'FontWeight', 'normal');
    hold(ax, 'off');
 
    lgd = legend([h1 h2 h3], {'Baixo', 'Médio', 'Alto'}, ...
        'Location', 'southoutside', 'Orientation', 'horizontal');
    set(lgd, 'FontName', fonte, 'FontSize', fs, 'FontWeight', 'normal', ...
        'Box', 'on', 'Color', 'w', 'Units', 'normalized');
    drawnow;
    set(ax, 'Position', pos);
    lp = get(lgd, 'Position');
    lp(1) = (1-lp(3))/2;
    lp(2) = 0.06;
    set(lgd, 'Position', lp);
    drawnow;

   
    raiz = fullfile(pwd, 'Figuras_artigo');
    if ~exist(raiz, 'dir'), mkdir(raiz); end
    base_pasta = fullfile(raiz, ['Trapezios_Cerevisiae_', datestr(now,'yyyymmdd_HHMMSS')]);
    pasta = base_pasta;
    contador = 1;
    while exist(pasta, 'dir')
        pasta = sprintf('%s_%02d', base_pasta, contador);
        contador = contador + 1;
    end
    mkdir(pasta);
    base = fullfile(pasta, 'Conjuntos_fuzzy_xilulose');
    print(fig, [base '.pdf'], '-dpdf', '-painters');
    print(fig, [base '.tif'], '-dtiff', '-r600');
    saveas(fig, [base '.fig']);
    fprintf('\nFigura exportada para:\n%s\n', pasta);
end

%  CALCULO TRAPEZIO.
function mi = calcular_mi(S, vetor)
    a = vetor(1); b = vetor(2); c = vetor(3); d = vetor(4);
    if S < a
        mi = 0;
    elseif S >= a && S < b
        mi = (S - a) / (b - a);
    elseif S >= b && S <= c
        mi = 1;
    elseif S > c && S <= d
        mi = (d - S) / (d - c);
    elseif S > d
        mi = 0;
    end
end

%  NORMALIZACAO DOS GRAUS DE ATIVACAO.
function w_norm = calcular_wi_norm(vetor_pesos)
    soma_pesos = sum(vetor_pesos);
    if soma_pesos == 0
        w_norm = [0, 0, 0];
    else
        w_norm = vetor_pesos / soma_pesos;
    end
end
