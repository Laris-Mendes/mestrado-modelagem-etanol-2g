
% 1. Extracao dos dados de entrada e saida
X_entrada = ssexp3(:, 1);
Y_experimental = ssexp3(:, 2);

% 2. Mapeamento dos modelos ANFIS carregados no workspace
modelos = who('ANFIS*');
num_modelos = length(modelos);
num_pontos = length(Y_experimental);
Matriz_Predicoes = zeros(num_pontos, num_modelos);
Matriz_Erros_Absolutos = zeros(num_pontos, num_modelos);
Erro_Global_Normalizado = zeros(1, num_modelos);

% 3. Avaliacao dos modelos e calculo dos erros: preservados
for i = 1:num_modelos
    fis = evalin('base', modelos{i});
    Y_predito = evalfis(X_entrada, fis);
    Matriz_Predicoes(:, i) = Y_predito;
    Erro_Absoluto = abs(Y_experimental - Y_predito);
    Matriz_Erros_Absolutos(:, i) = Erro_Absoluto;
    Erro_Global_Normalizado(i) = norm(Erro_Absoluto) / norm(Y_experimental);
end

% 4. Tabela de erros
fprintf('--- Tabela de Erros Absolutos (|Exp - Predito|) ---\n');
fprintf('Substrato\t');
for i = 1:num_modelos
    fprintf('%-15s\t', modelos{i});
end
fprintf('\n');
for p = 1:num_pontos
    fprintf('%.4f\t\t', X_entrada(p));
    for i = 1:num_modelos
        fprintf('%-15.4f\t', Matriz_Erros_Absolutos(p, i));
    end
    fprintf('\n');
end

% 5. Erro global normalizado
fprintf('\n--- Erro Global Normalizado (norm(Erro)/norm(Exp)) ---\n');
for i = 1:num_modelos
    fprintf('%-15s:\t%.4f\n', modelos{i}, Erro_Global_Normalizado(i));
end

% 6. Matrizes no workspace
assignin('base', 'Predicoes_ANFIS', Matriz_Predicoes);
assignin('base', 'Erros_Absolutos_ANFIS', Matriz_Erros_Absolutos);
assignin('base', 'Erro_Global_Norm_ANFIS', Erro_Global_Normalizado);
fprintf('\nMatrizes salvas no workspace.\n');

% 7. Ordenacao conjunta preservada
[X_ordenado, idx_ordenacao] = sort(X_entrada);
Y_exp_ordenado = Y_experimental(idx_ordenacao);
Predicoes_Ordenadas = Matriz_Predicoes(idx_ordenacao, :);


fonte = 'Times New Roman';
tamanho_fonte = 16;

numero_colunas = 3;
numero_linhas = ceil((num_modelos + 1) / numero_colunas);
altura_legenda = 0.85 * numero_linhas;
largura_figura = 24;
altura_figura = 17 + altura_legenda;
fig = figure('Name', 'Analise de Predicoes ANFIS', 'Color', 'w', ...
    'NumberTitle', 'off', 'Units', 'centimeters', ...
    'Position', [2 2 largura_figura altura_figura], ...
    'Renderer', 'painters', 'InvertHardcopy', 'off');


pos_eixo = [3.2, altura_legenda + 3.2, largura_figura - 4.2, 12];
ax = axes('Parent', fig, 'Units', 'centimeters', 'Position', pos_eixo);
hold(ax, 'on');

set(ax, 'FontName', fonte, 'FontUnits', 'points', ...
    'FontSize', tamanho_fonte, 'FontWeight', 'normal', ...
    'Box', 'on', 'LineWidth', 1, 'Color', 'w', ...
    'XColor', 'k', 'YColor', 'k', 'TickDir', 'in', ...
    'XMinorTick', 'on', 'YMinorTick', 'on', ...
    'XGrid', 'off', 'YGrid', 'off', 'XMinorGrid', 'off', 'YMinorGrid', 'off');


h_series = cell(1, num_modelos + 1);
cores = lines(num_modelos);
marcadores = {'s', '^', 'd', 'v', '>', '<', 'p', 'h', '*', '+', 'x', 'o'};
estilos = {'--', '-.', ':', '-'};
for i = 1:num_modelos
    idx_marcador = mod(i-1, length(marcadores)) + 1;
    
    h_series{i+1} = plot(ax, X_ordenado, Predicoes_Ordenadas(:, i), ...
        'LineStyle', estilos{mod(i-1,length(estilos))+1}, ...
        'Marker', marcadores{idx_marcador}, 'Color', cores(i,:), ...
        'LineWidth', 1.8, 'MarkerSize', 6);
end

h_series{1} = plot(ax, X_ordenado, Y_exp_ordenado, 'ks', ...
    'LineStyle', 'none', 'MarkerSize', 7, 'MarkerFaceColor', 'k', 'LineWidth', 1);
hold(ax, 'off');


title(ax, 'Células: dados experimentais e predições ANFIS', ...
    'FontName', fonte, 'FontSize', tamanho_fonte, 'FontWeight', 'normal');
xlabel(ax, 'Substrato (g L^{-1})', 'FontName', fonte, ...
    'FontSize', tamanho_fonte, 'FontWeight', 'normal', 'Interpreter', 'tex');
ylabel(ax, 'Células (g L^{-1})', 'FontName', fonte, ...
    'FontSize', tamanho_fonte, 'FontWeight', 'normal', 'Interpreter', 'tex');

lim_x = [min(X_ordenado), max(X_ordenado)];
if lim_x(1) == lim_x(2)
    margem_x = max(1, abs(lim_x(1)) * 0.05);
    lim_x = lim_x + [-margem_x, margem_x];
end
set(ax, 'XLim', lim_x);


textos_legenda = [{'Dados experimentais'}, modelos(:)'];
lgd = legend([h_series{:}], textos_legenda, 'Location', 'southoutside');
set(lgd, 'FontName', fonte, 'FontUnits', 'points', ...
    'FontSize', tamanho_fonte, 'FontWeight', 'normal', ...
    'Interpreter', 'none', 'Orientation', 'vertical', ...
    'Box', 'on', 'Color', 'w', 'Units', 'centimeters');

legenda_nativa = true;
try
    set(lgd, 'NumColumns', numero_colunas);
catch
    legenda_nativa = false;
    delete(lgd);
end
if legenda_nativa
drawnow;
pos_legenda = get(lgd, 'Position');

altura_legenda = pos_legenda(4);
largura_figura = max(largura_figura, pos_legenda(3) + 2);
altura_figura = 17 + altura_legenda;
set(fig, 'Position', [2 2 largura_figura altura_figura]);
set(ax, 'Position', [3.2, altura_legenda + 3.2, largura_figura - 4.2, 12]);
pos_legenda(1) = (largura_figura - pos_legenda(3))/2;
pos_legenda(2) = 0.5;
set(lgd, 'Position', pos_legenda);
drawnow;
else
    
    legendas_colunas = cell(1, numero_colunas);
    eixos_legenda = cell(1, numero_colunas);
    largura_colunas = zeros(1, numero_colunas);
    altura_colunas = zeros(1, numero_colunas);
    for coluna = 1:numero_colunas
        indices = (coluna-1)*numero_linhas+1:min(coluna*numero_linhas, num_modelos+1);
        if isempty(indices), continue; end
        ax_leg = axes('Parent', fig, 'Units', 'centimeters', ...
            'Position', [1 0.5 1 1], 'Visible', 'off');
        eixos_legenda{coluna} = ax_leg;
        hold(ax_leg, 'on');
        handles_legenda = cell(1, length(indices));
        for j = 1:length(indices)
            h_original = h_series{indices(j)};
            handles_legenda{j} = plot(ax_leg, NaN, NaN, ...
                'Color', get(h_original, 'Color'), ...
                'LineStyle', get(h_original, 'LineStyle'), ...
                'LineWidth', get(h_original, 'LineWidth'), ...
                'Marker', get(h_original, 'Marker'), ...
                'MarkerSize', get(h_original, 'MarkerSize'), ...
                'MarkerFaceColor', get(h_original, 'MarkerFaceColor'));
        end
        legendas_colunas{coluna} = legend([handles_legenda{:}], textos_legenda(indices));
        set(legendas_colunas{coluna}, 'FontName', fonte, 'FontSize', tamanho_fonte, ...
            'Interpreter', 'none', 'Box', 'off', 'Units', 'centimeters');
        drawnow;
        p_leg = get(legendas_colunas{coluna}, 'Position');
        largura_colunas(coluna) = p_leg(3);
        altura_colunas(coluna) = p_leg(4);
    end
    altura_legenda = max(altura_colunas);
    largura_total = sum(largura_colunas) + 1.0*(numero_colunas-1);
    largura_figura = max(largura_figura, largura_total+2);
    altura_figura = 17 + altura_legenda;
    set(fig, 'Position', [2 2 largura_figura altura_figura]);
    set(ax, 'Position', [3.2 altura_legenda+3.2 largura_figura-4.2 12]);
    inicio_x = (largura_figura-largura_total)/2;
    for coluna = 1:numero_colunas
        if isempty(legendas_colunas{coluna}), continue; end
        set(legendas_colunas{coluna}, 'Position', ...
            [inicio_x 0.5+altura_legenda-altura_colunas(coluna) ...
             largura_colunas(coluna) altura_colunas(coluna)]);
        inicio_x = inicio_x+largura_colunas(coluna)+1.0;
    end
    drawnow;
end


set(fig, 'PaperUnits', 'centimeters', 'PaperSize', [largura_figura altura_figura], ...
    'PaperPosition', [0 0 largura_figura altura_figura], 'PaperPositionMode', 'manual');
raiz_figuras = fullfile(pwd, 'Figuras_artigo');
if ~exist(raiz_figuras, 'dir'), mkdir(raiz_figuras); end
pasta_base = fullfile(raiz_figuras, ['ANFIS_ssexp3_', datestr(now, 'yyyymmdd_HHMMSS')]);
pasta_figuras = pasta_base;
contador_pasta = 1;
while exist(pasta_figuras, 'dir')
    pasta_figuras = sprintf('%s_%02d', pasta_base, contador_pasta);
    contador_pasta = contador_pasta + 1;
end
mkdir(pasta_figuras);
base_figura = fullfile(pasta_figuras, 'Comparacao_Predicoes_ANFIS_ssexp3');
print(fig, [base_figura '.pdf'], '-dpdf', '-painters');
print(fig, [base_figura '.tif'], '-dtiff', '-r600');
saveas(fig, [base_figura '.fig']);
fprintf('\nFigura exportada para:\n%s\n', pasta_figuras);
