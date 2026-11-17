function TesteFuzzySensibilidade()

% ANALISE DE SENSIBILIDADE + FUZZY + OTIMIZACAO DE REGRAS
% Xilulose + S. cerevisiae -> xilitol + etanol (com reassimilacao de P2)
clc; close all; 

%% PARAMETROS BASE E CONFIGURACOES GLOBAIS
mu_max1 = 0.0177;  % S. cerevisiae
Ks1_base = 9.2646;         

% Rendimentos globais e taxa de reassimilacao
Y_X1S1 = 0.0759; % Biomassa de S. cerevisiae
Y_P1S1 = 0.3230; % Etanol por S. cerevisiae
Y_P2S1 = 0.2611; % Xilitol por S. cerevisiae
kc_base = 0.00905; % Taxa de reassimilacao do xilitol (Kc)

% Condicoes iniciais e tempo
Y0 = [0.83, 12.2, 0, 0];
tspan = [0 96];
opcoes = odeset('NonNegative', 1:4);
variacoes = [-0.3, -0.25, -0.20, -0.15, -0.10, -0.05, 0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.3];


%% DADOS EXPERIMENTAIS E CLUSTERS
% Variaveis de Tempo e Concentracao 
t_exp = [0, 24, 48, 72, 96];
X_exp = [0.83, 1.13, 1.27, 1.47, 1.56]; 
S_exp = [12.2, 10.68, 7.50, 5.12, 2.62];  
E_exp = [0, 0.95, 2.22, 2.58, 3.09];
Xi_exp = [0, 1.01, 2.23, 2.83, 2.50];

% Formato para os graficos de sensibilidade
exp_X1 = [t_exp', X_exp'];
exp_S1 = [t_exp', S_exp'];
exp_P1 = [t_exp', E_exp'];
exp_P2 = [t_exp', Xi_exp'];
dados_exp = {exp_X1, exp_S1, exp_P1, exp_P2};

% Matriz de Experimentos para calculo de erro
Y_exp_matriz = [X_exp', S_exp', E_exp', Xi_exp'];


traj_mu = cell(1, length(variacoes));
traj_ks = cell(1, length(variacoes));
for i = 1:length(variacoes)
    v = variacoes(i);
    [t_mu, Y_mu] = ode45(@(t,Y) modelo_contois_scerevisiae( ...
        t, Y, mu_max1*(1+v), Ks1_base, ...
        Y_X1S1, Y_P1S1, Y_P2S1, kc_base), tspan, Y0, opcoes);
    [t_ks, Y_ks] = ode45(@(t,Y) modelo_contois_scerevisiae( ...
        t, Y, mu_max1, Ks1_base*(1+v), ...
        Y_X1S1, Y_P1S1, Y_P2S1, kc_base), tspan, Y0, opcoes);
    traj_mu{i} = struct('t', t_mu, 'Y', Y_mu);
    traj_ks{i} = struct('t', t_ks, 'Y', Y_ks);
end


pasta_figuras = criar_pasta_figuras();
fig_sens = desenhar_sensibilidade( ...
    traj_mu, traj_ks, variacoes, t_exp, Y_exp_matriz);
exportar_figura_artigo(fig_sens, pasta_figuras, '01_Sensibilidade_mu_Ks');

%% VALIDACAO E COMPARACAO: FIXO VS FUZZY

[t_fixo, Y_fixo]         = ode45(@(t,Y) modelo_contois_scerevisiae(t, Y, mu_max1, Ks1_base, Y_X1S1, Y_P1S1, Y_P2S1, kc_base), tspan, Y0, opcoes);
[t_fuzzy, Y_fuzzy]       = ode45(@(t,Y) edo_modelo_fuzzy(t, Y, Y_X1S1, Y_P1S1, Y_P2S1, kc_base), tspan, Y0, opcoes);
[t_fuzzy_Ks, Y_fuzzy_Ks] = ode45(@(t,Y) edo_modelo_fuzzy_Ks(t, Y, Y_X1S1, Y_P1S1, Y_P2S1, mu_max1, kc_base), tspan, Y0, opcoes);
[t_fuzzy_mu, Y_fuzzy_mu] = ode45(@(t,Y) edo_modelo_fuzzy_mu(t, Y, Y_X1S1, Y_P1S1, Y_P2S1, Ks1_base, kc_base), tspan, Y0, opcoes);


fig_comp = desenhar_comparacao( ...
    {t_fixo, t_fuzzy, t_fuzzy_Ks, t_fuzzy_mu}, ...
    {Y_fixo, Y_fuzzy, Y_fuzzy_Ks, Y_fuzzy_mu}, ...
    t_exp, Y_exp_matriz);
exportar_figura_artigo(fig_comp, pasta_figuras, '02_Comparacao_fixo_fuzzy');
fprintf('\nFiguras exportadas para:\n%s\n', pasta_figuras);

%% CALCULOS DE ERRO (RMSE, NORMALIZADO E PORCENTAGEM)

calc_rmse = @(sim, exp) sqrt(mean((sim - exp).^2, 1));
range_exp = max(Y_exp_matriz, [], 1) - min(Y_exp_matriz, [], 1);
calc_nrmse = @(rmse) rmse ./ range_exp; % Erro normalizado (NRMSE)

Y_fixo_int   = interp1(t_fixo, Y_fixo, t_exp);
Y_fuz_int    = interp1(t_fuzzy, Y_fuzzy, t_exp);
Y_fuz_Ks_int = interp1(t_fuzzy_Ks, Y_fuzzy_Ks, t_exp);
Y_fuz_mu_int = interp1(t_fuzzy_mu, Y_fuzzy_mu, t_exp);

% Calcula RMSE
rmse_fixo = calc_rmse(Y_fixo_int, Y_exp_matriz);
rmse_fuz  = calc_rmse(Y_fuz_int, Y_exp_matriz);
rmse_Ks   = calc_rmse(Y_fuz_Ks_int, Y_exp_matriz);
rmse_mu   = calc_rmse(Y_fuz_mu_int, Y_exp_matriz);

% Calcula NRMSE
nrmse_fixo = calc_nrmse(rmse_fixo);
nrmse_fuz  = calc_nrmse(rmse_fuz);
nrmse_Ks   = calc_nrmse(rmse_Ks);
nrmse_mu   = calc_nrmse(rmse_mu);

% Calcula Porcentagem (%)
perc_fixo = nrmse_fixo * 100;
perc_fuz  = nrmse_fuz * 100;
perc_Ks   = nrmse_Ks * 100;
perc_mu   = nrmse_mu * 100;

fprintf('\n================================================================================================================================================\n');
fprintf('   CALCULO DE ERRO: RMSE (g/L) | NRMSE (Adimensional) | Erro Percentual (%%)\n');
fprintf('================================================================================================================================================\n');
fprintf('Modelo         | Biomassa (RMSE | NRMSE | %%) | Xilulose (RMSE | NRMSE | %%) | Etanol (RMSE | NRMSE | %%) | Xilitol (RMSE | NRMSE | %%) \n');
fprintf('------------------------------------------------------------------------------------------------------------------------------------------------\n');
fprintf('Fixo           | %6.4f | %5.4f | %5.1f%% | %6.4f | %5.4f | %5.1f%% | %6.4f | %5.4f | %5.1f%% | %6.4f | %5.4f | %5.1f%%\n', ...
    rmse_fixo(1), nrmse_fixo(1), perc_fixo(1), rmse_fixo(2), nrmse_fixo(2), perc_fixo(2), rmse_fixo(3), nrmse_fixo(3), perc_fixo(3), rmse_fixo(4), nrmse_fixo(4), perc_fixo(4));
fprintf('Fuzzy Completo | %6.4f | %5.4f | %5.1f%% | %6.4f | %5.4f | %5.1f%% | %6.4f | %5.4f | %5.1f%% | %6.4f | %5.4f | %5.1f%%\n', ...
    rmse_fuz(1), nrmse_fuz(1), perc_fuz(1), rmse_fuz(2), nrmse_fuz(2), perc_fuz(2), rmse_fuz(3), nrmse_fuz(3), perc_fuz(3), rmse_fuz(4), nrmse_fuz(4), perc_fuz(4));
fprintf('Fuzzy so K_s   | %6.4f | %5.4f | %5.1f%% | %6.4f | %5.4f | %5.1f%% | %6.4f | %5.4f | %5.1f%% | %6.4f | %5.4f | %5.1f%%\n', ...
    rmse_Ks(1), nrmse_Ks(1), perc_Ks(1), rmse_Ks(2), nrmse_Ks(2), perc_Ks(2), rmse_Ks(3), nrmse_Ks(3), perc_Ks(3), rmse_Ks(4), nrmse_Ks(4), perc_Ks(4));
fprintf('Fuzzy so mi_max| %6.4f | %5.4f | %5.1f%% | %6.4f | %5.4f | %5.1f%% | %6.4f | %5.4f | %5.1f%% | %6.4f | %5.4f | %5.1f%%\n', ...
    rmse_mu(1), nrmse_mu(1), perc_mu(1), rmse_mu(2), nrmse_mu(2), perc_mu(2), rmse_mu(3), nrmse_mu(3), perc_mu(3), rmse_mu(4), nrmse_mu(4), perc_mu(4));
fprintf('================================================================================================================================================\n');
fprintf('ERRO MEDIO GLOBAL (%%) -> Fixo: %.2f%% | Fuzzy Completo: %.2f%% | Fuzzy Ks: %.2f%% | Fuzzy mi_max: %.2f%%\n', ...
    mean(perc_fixo), mean(perc_fuz), mean(perc_Ks), mean(perc_mu));
fprintf('================================================================================================================================================\n\n');


%% OTIMIZACAO DO FUZZY COM LIMITES ABSOLUTOS DE +- 30%

mu_max_regras_base = [0.0177, 0.015045, 0.01239]; % Baixo, Medio, Alto
Ks_regras_base     = [9.2646, 11.58075, 12.04398]; % Baixo, Medio, Alto

% Limites absolutos 
lim_mu = [mu_max1 * 0.70, mu_max1 * 1.30];
lim_Ks = [Ks1_base * 0.70, Ks1_base * 1.30];

disp('Otimizando 6 regras fuzzy garantindo limites estritos de +- 30% em relacao ao parametro original...');

norm_mu = max(0, min(1, (mu_max_regras_base - lim_mu(1)) / (lim_mu(2) - lim_mu(1))));
norm_Ks = max(0, min(1, (Ks_regras_base - lim_Ks(1)) / (lim_Ks(2) - lim_Ks(1))));

U0_mu = asin(2 * norm_mu - 1);
U0_Ks = asin(2 * norm_Ks - 1);
U0 = [U0_mu, U0_Ks]; 

fun_obj = @(U) funcao_objetivo_fuzzy(U, t_exp, Y0, opcoes, Y_X1S1, Y_P1S1, Y_P2S1, Y_exp_matriz, mu_max1, Ks1_base, kc_base);

opt_fmin = optimset('Display', 'off', 'TolX', 1e-4, 'TolFun', 1e-4, 'MaxFunEvals', 2500);
U_opt = fminsearch(fun_obj, U0, opt_fmin);


mu_max_otimizado = lim_mu(1) + (lim_mu(2) - lim_mu(1)) * (sin(U_opt(1:3)) + 1) / 2;
Ks_otimizado     = lim_Ks(1) + (lim_Ks(2) - lim_Ks(1)) * (sin(U_opt(4:6)) + 1) / 2;

% Simulacao final do modelo fuzzy livre para verificar o RMSE
[t_dummy, Y_opt_int] = ode45(@(t,Y) edo_modelo_fuzzy_livre(t, Y, Y_X1S1, Y_P1S1, Y_P2S1, mu_max_otimizado, Ks_otimizado, kc_base), t_exp, Y0, opcoes);

% Calculo do erro para as regras otimizadas
rmse_atual_opt = calc_rmse(Y_opt_int, Y_exp_matriz);
nrmse_atual_opt = calc_nrmse(rmse_atual_opt);
perc_atual_opt = nrmse_atual_opt * 100;

melhor_rmse_global = mean(rmse_atual_opt);
melhor_nrmse_global = mean(nrmse_atual_opt);
melhor_perc_global = mean(perc_atual_opt);

perc_mu_max_otim = ((mu_max_otimizado - mu_max1*ones(1,3)) / mu_max1) * 100;
perc_Ks_otim     = ((Ks_otimizado - Ks1_base*ones(1,3)) / Ks1_base) * 100;

fprintf('\n==========================================================================================\n');
fprintf('   RESULTADO DA OTIMIZACAO RIGOROSA: REGRAS COM LIMITES ABSOLUTOS\n');
fprintf('==========================================================================================\n');
fprintf('O algoritmo otimizou as 6 regras garantindo matematicamente que \nnenhuma ultrapasse a banda de +-30%% do valor Fixo original.\n\n');
fprintf('Regras Otimizadas e Variacao Final em relacao ao Ponto Base Fixo (mu_max = %.4f | Ks = %.4f):\n\n', mu_max1, Ks1_base);
fprintf('Nivel Substrato | mu_max Otim. | Variacao (%%) | Ks Otimizado | Variacao (%%)\n');
fprintf('----------------|--------------|--------------|--------------|--------------\n');
fprintf('Baixo           | %12.6f | %+11.1f%% | %12.6f | %+11.1f%%\n', mu_max_otimizado(1), perc_mu_max_otim(1), Ks_otimizado(1), perc_Ks_otim(1));
fprintf('Medio           | %12.6f | %+11.1f%% | %12.6f | %+11.1f%%\n', mu_max_otimizado(2), perc_mu_max_otim(2), Ks_otimizado(2), perc_Ks_otim(2));
fprintf('Alto            | %12.6f | %+11.1f%% | %12.6f | %+11.1f%%\n', mu_max_otimizado(3), perc_mu_max_otim(3), Ks_otimizado(3), perc_Ks_otim(3));
fprintf('==========================================================================================\n');
fprintf('ERROS DO MODELO OTIMIZADO:\n');
fprintf('Erro Global (RMSE) : %.4f g/L\n', melhor_rmse_global);
fprintf('Erro Normalizado   : %.4f\n', melhor_nrmse_global);
fprintf('Erro Percentual (%%): %.2f%%\n', melhor_perc_global);
fprintf('==========================================================================================\n\n');

end

%% FUNCOES LOCAIS (EDOs, Logica Fuzzy e Otimizacao)

function erro_total = funcao_objetivo_fuzzy(U, t_exp, Y0, opcoes, Y_X1S1, Y_P1S1, Y_P2S1, Y_exp_matriz, mu_base_global, Ks_base_global, kc)
    % Limites globais restritos a 30% do ponto base original
    lim_mu = [mu_base_global * 0.70, mu_base_global * 1.30];
    lim_Ks = [Ks_base_global * 0.70, Ks_base_global * 1.30];
    
    % Transformacao trigonometrica: O seno varia de -1 a 1. 
    % A operacao (sin(U) + 1)/2 mapeia qualquer valor livre U estritamente 
    % para o intervalo [0, 1]. Isso trava os parametros dentro dos limites globais.
    mu_regras = lim_mu(1) + (lim_mu(2) - lim_mu(1)) * (sin(U(1:3)) + 1) / 2;
    Ks_regras = lim_Ks(1) + (lim_Ks(2) - lim_Ks(1)) * (sin(U(4:6)) + 1) / 2;
    
    [t_dummy, Y_sim] = ode45(@(t,Y) edo_modelo_fuzzy_livre(t, Y, Y_X1S1, Y_P1S1, Y_P2S1, mu_regras, Ks_regras, kc), t_exp, Y0, opcoes);
    
    if size(Y_sim, 1) < length(t_exp)
        erro_total = 1e6;
    else
        rmse_atual = sqrt(mean((Y_sim - Y_exp_matriz).^2, 1));
        erro_total = mean(rmse_atual);
    end
end

function dYdt = modelo_contois_scerevisiae(t, Y, mu_max, Ks, Y_X1S1, Y_P1S1, Y_P2S1, kc)
    X1 = Y(1); 
    S1 = Y(2); 
    P2 = Y(4);
    
    if S1 < 1e-4 
        dX1dt = 0; 
        dS1dt = 0; 
        dP1dt = 0; 
        dP2dt = -kc * P2; % Reassimilacao continua mesmo sem substrato
    else
        mu1 = (mu_max) * (S1 / (Ks * X1 + S1 + eps));
        dX1dt = mu1 * X1;
        dS1dt = -(dX1dt / Y_X1S1);
        dP1dt = (Y_P1S1 * (-dS1dt));
        dP2dt = (Y_P2S1 * (-dS1dt)) - kc * P2;
    end
    
    dYdt = [dX1dt; dS1dt; dP1dt; dP2dt];
end

function dYdt = edo_modelo_fuzzy(t, Y, Y_X1S1, Y_P1S1, Y_P2S1, kc)
    X1 = Y(1); 
    S1 = Y(2); 
    P2 = Y(4);
    
    if S1 < 1e-4 
        dX1dt = 0; 
        dS1dt = 0; 
        dP1dt = 0; 
        dP2dt = -kc * P2;
    else
        sub_baixo = [0 0 2.9300 5.8604];
        sub_media = [2.9300 5.8604 7.8604 11.4505];
        sub_alta  = [7.8604 11.4505 12.2 12.2];
        mu_max_regras = [0.0177, 0.015045, 0.01239]; 
        Ks_regras     = [9.2646, 11.58075, 12.04398]; 
            
        w_norm = obter_pesos_fuzzy(S1, sub_baixo, sub_media, sub_alta);
        Ks_fuzzy = sum(w_norm .* Ks_regras);
        mu_max_fuzzy = sum(w_norm .* mu_max_regras);
        
        mu_c = (mu_max_fuzzy * S1) / (Ks_fuzzy * X1 + S1 + eps);
        dX1dt = mu_c * X1;
        dS1dt = -(dX1dt / Y_X1S1);
        dP1dt = (Y_P1S1 * (-dS1dt));
        dP2dt = (Y_P2S1 * (-dS1dt)) - kc * P2;
    end
    
    dYdt = [dX1dt; dS1dt; dP1dt; dP2dt];
end

function dYdt = edo_modelo_fuzzy_Ks(t, Y, Y_X1S1, Y_P1S1, Y_P2S1, mu_max_fixo, kc)
    X1 = Y(1); 
    S1 = Y(2); 
    P2 = Y(4);
    
    if S1 < 1e-4
        dX1dt = 0; 
        dS1dt = 0; 
        dP1dt = 0; 
        dP2dt = -kc * P2;
    else
        sub_baixo = [0 0 2.9300 5.8604];
        sub_media = [2.9300 5.8604 7.8604 11.4505];
        sub_alta  = [7.8604 11.4505 12.2 12.2];
        Ks_regras     = [9.2646, 11.58075, 12.04398];
        
        w_norm = obter_pesos_fuzzy(S1, sub_baixo, sub_media, sub_alta);
        Ks_fuzzy = sum(w_norm .* Ks_regras);
        
        mu_c = (mu_max_fixo * S1) / (Ks_fuzzy * X1 + S1 + eps);
        dX1dt = mu_c * X1;
        dS1dt = -(dX1dt / Y_X1S1);
        dP1dt = (Y_P1S1 * (-dS1dt));
        dP2dt = (Y_P2S1 * (-dS1dt)) - kc * P2;
    end
    
    dYdt = [dX1dt; dS1dt; dP1dt; dP2dt];
end

function dYdt = edo_modelo_fuzzy_mu(t, Y, Y_X1S1, Y_P1S1, Y_P2S1, Ks_fixo, kc)
    X1 = Y(1); 
    S1 = Y(2); 
    P2 = Y(4);
    
    if S1 < 1e-4
        dX1dt = 0; 
        dS1dt = 0; 
        dP1dt = 0; 
        dP2dt = -kc * P2;
    else
        sub_baixo = [0 0 2.9300 5.8604];
        sub_media = [2.9300 5.8604 7.8604 11.4505];
        sub_alta  = [7.8604 11.4505 12.2 12.2];
        mu_max_regras = [0.0177, 0.015045, 0.01239]; 
        
        w_norm = obter_pesos_fuzzy(S1, sub_baixo, sub_media, sub_alta);
        mu_max_fuzzy = sum(w_norm .* mu_max_regras);
        
        mu_c = (mu_max_fuzzy * S1) / (Ks_fixo * X1 + S1 + eps);
        dX1dt = mu_c * X1;
        dS1dt = -(dX1dt / Y_X1S1);
        dP1dt = (Y_P1S1 * (-dS1dt));
        dP2dt = (Y_P2S1 * (-dS1dt)) - kc * P2;
    end
    
    dYdt = [dX1dt; dS1dt; dP1dt; dP2dt];
end

function dYdt = edo_modelo_fuzzy_livre(t, Y, Y_X1S1, Y_P1S1, Y_P2S1, mu_max_regras, Ks_regras, kc)
    X1 = Y(1); 
    S1 = Y(2); 
    P2 = Y(4);
    
    if S1 < 1e-4
        dX1dt = 0; 
        dS1dt = 0; 
        dP1dt = 0; 
        dP2dt = -kc * P2;
    else
        sub_baixo = [0 0 2.9300 5.8604];
        sub_media = [2.9300 5.8604 7.8604 11.4505];
        sub_alta  = [7.8604 11.4505 12.2 12.2];
        
        w_norm = obter_pesos_fuzzy(S1, sub_baixo, sub_media, sub_alta);
        Ks_fuzzy = sum(w_norm .* Ks_regras);
        mu_max_fuzzy = sum(w_norm .* mu_max_regras);
        
        mu_c = (mu_max_fuzzy * S1) / (Ks_fuzzy * X1 + S1 + eps);
        dX1dt = mu_c * X1;
        dS1dt = -(dX1dt / Y_X1S1);
        dP1dt = (Y_P1S1 * (-dS1dt));
        dP2dt = (Y_P2S1 * (-dS1dt)) - kc * P2;
    end
    
    dYdt = [dX1dt; dS1dt; dP1dt; dP2dt];
end

function w_norm = obter_pesos_fuzzy(S1, sub_baixo, sub_media, sub_alta)
    mi_baixo = calcular_mi_interno(S1, sub_baixo);
    mi_media = calcular_mi_interno(S1, sub_media);
    mi_alta  = calcular_mi_interno(S1, sub_alta);
    
    pesos = [mi_baixo, mi_media, mi_alta];
    soma_pesos = sum(pesos);
    
    if soma_pesos == 0
        w_norm = [0, 0, 0];
    else
        w_norm = pesos / soma_pesos;
    end
end

function mi = calcular_mi_interno(S, vetor)
    a = vetor(1); 
    b = vetor(2); 
    c = vetor(3); 
    d = vetor(4);
    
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
    
    if a == b && S == a
        mi = 1;
    end
    
    if c == d && S == d
        mi = 1;
    end
end



function fig = desenhar_sensibilidade(traj_mu, traj_ks, variacoes, t_exp, Y_exp)
   
    fig = nova_figura_artigo('Sensibilidade: mu_max e Ks', 26, 36);
    nomes = {'Biomassa', 'Xilulose', 'Etanol', 'Xilitol'};
    parametros = {'\mu_{max}', 'K_s'};
    trajetorias = {traj_mu, traj_ks};
    cores = jet(length(variacoes));
    colormap(cores);
    indice_base = find(abs(variacoes) < 1e-12, 1);
    assert(~isempty(indice_base), 'Deve existir uma variacao igual a zero.');
    letras = 'abcdefgh';
    x = [0.105, 0.535];
  
    y = [0.800, 0.565, 0.330, 0.095];

    for k = 1:4
        
        valores = Y_exp(:,k);
        for i = 1:length(variacoes)
            valores = [valores; traj_mu{i}.Y(:,k); traj_ks{i}.Y(:,k)];
        end
        limites = limites_concentracao(valores);
        for coluna = 1:2
            
            pos = [x(coluna), y(k), 0.30, 0.130];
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
                'XTick', t_exp, 'YLim', limites);
            
            caxis(ax, [100*min(variacoes)-2.5, 100*max(variacoes)+2.5]);
            rotular_painel(ax, ...
                sprintf('(%c) %s: %s', letras(2*k-2+coluna), nomes{k}, parametros{coluna}));
            hold(ax, 'off');
        end
    end

    
    cb = colorbar('peer', ax);
    set(ax, 'Position', pos);
    set(cb, 'Units', 'normalized', 'Position', [0.895, 0.095, 0.018, 0.835], ...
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

function fig = desenhar_comparacao(tempos, series, t_exp, Y_exp)
    
    fig = nova_figura_artigo('Comparacao: fixo e fuzzy', 24, 25);
    titulos = {'(a) Biomassa', '(b) Xilulose', '(c) Etanol', '(d) Xilitol'};
    cores = [0.00 0.30 0.75; 0.80 0.10 0.10; ...
             0.00 0.50 0.25; 0.49 0.18 0.56];
    estilos = {'-', '--', ':', '-.'};
    
    posicoes = [0.12 0.67 0.35 0.26; 0.61 0.67 0.35 0.26; ...
                0.12 0.24 0.35 0.26; 0.61 0.24 0.35 0.26];
    for k = 1:4
        ax = axes('Parent', fig, 'Units', 'normalized', ...
            'Position', posicoes(k,:));
        aplicar_estilo_artigo(ax);
        hold(ax, 'on');
        h = cell(1,5);
        valores = Y_exp(:,k);
        for j = 1:4
            h{j} = plot(ax, tempos{j}, series{j}(:,k), ...
                'Color', cores(j,:), 'LineStyle', estilos{j}, 'LineWidth', 1.8);
            valores = [valores; series{j}(:,k)];
        end
        h{5} = plot(ax, t_exp, Y_exp(:,k), 'ks', 'LineStyle', 'none', ...
            'MarkerFaceColor', 'k', 'MarkerSize', 5.5, 'LineWidth', 1);
        set(ax, 'XLim', [t_exp(1), t_exp(end)], 'XTick', t_exp, ...
            'YLim', limites_concentracao(valores));
        rotular_painel(ax, titulos{k});
        hold(ax, 'off');
    end
    lgd = legend([h{:}], {'Modelo fixo', 'Fuzzy completo', ...
        'Fuzzy somente K_s', 'Fuzzy somente \mu_{max}', 'Dados experimentais'}, ...
        'Location', 'southoutside');
    formatar_legenda(lgd);
    drawnow;
    set(ax, 'Position', posicoes(4,:));
    lp = get(lgd, 'Position');
    lp(1) = (1-lp(3))/2;
    lp(2) = 0.015;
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
    base = fullfile(raiz, ['Fuzzy_', datestr(now, 'yyyymmdd_HHMMSS')]);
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
