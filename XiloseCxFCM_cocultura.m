%Método automático para gerar as Funções de Pertinência (FP)
%Dados Cocultura - Xilose - Concentração de células
%Matriz de entrada de dados - concentração de xilose e Cx
data = [
    41.25  0.72;
    35.00  2.88;
    13.80  4.67;
    0.62   4.56;
    1.25   2.78;
    0.62   2.56;
  ];

% Número de clusters
nClusters = 3;

%(fmc aprende onde estão os grupos e retorna duas saidas center e U)
% center - apresenta as coordenadas dos centros dos grupos encontrados 
%U - matriz de pertinência - chance de pertencer a cada um dos grupos (1, 2
%ou 3 ) com grau entre 0 e 1

% Executar fuzzy c-means 
[center, U] = fcm(data, nClusters);

% Mostrar informações
disp('Centros dos clusters (não ordenados):');
disp(center);

disp('Matriz de pertinência U:');
disp(U);

% ----------------------------------------------------------
% 1) Cálculo dos limites rígidos (clássicos) entre clusters
% ----------------------------------------------------------

% Ordenar centros pelo eixo Xilose (coluna 1)
[C_sorted, ordem] = sortrows(center, 1);

%sortrows - coloca em ordem crescente 

disp('Centros ordenados pelo eixo Xilose:');
disp(C_sorted);

% Pontos médios entre centros consecutivos - limites clássicos
limites = zeros(nClusters - 1, 1);
for i = 1:nClusters-1
    limites(i) = (C_sorted(i,1) + C_sorted(i+1,1)) / 2;
end

disp('Limites rígidos (pontos médios entre centros):');
for i = 1:length(limites)
    fprintf('Limite entre Cluster %d e %d = %.4f\n', i, i+1, limites(i));
end

% ------------------------------------------------------------------------------
% 2) Definir cluster dominante de cada ponto (para grafico)
% ------------------------------------------------------------------------------

%defuzzificação prática, analise a matriz U e determina em qual cluster
%cada ponto tem maior pontuação de pertinência 
%idx é um vetor que armazena o numero do cluster para casa par de dados

[a, idx] = max(U);   % 'a' é variável dummy
idx = idx';          % transformar linha em coluna

% Exibir cada ponto com cor do cluster
figure;
hold on;

% Paleta simples com 3 cores
colors = {'ro','bo','go','mo','co','yo','ko'};

for i = 1:length(idx)
    plot(data(i,1), data(i,2), colors{idx(i)}, ...
        'MarkerSize', 8, 'LineWidth', 2);
end

% Plotar centros
plot(center(:,1), center(:,2), 'kx', 'MarkerSize', 15, 'LineWidth', 3);

xlabel('Xilose');
ylabel('Cx - Cocultura');
title('Clusters com Fuzzy C-Means (MATLAB 2007b)');
grid on;
hold off;