function Comparacao_Fixo_Fuzzy_Stipitis()
  
    % COLUNA 1 = INICIAL; COLUNA 2 = PARAMETROS OTIMIZADOS.
   
    fprintf('\nCOLUNA 1: NAO OTIMIZADO PARAMETROS INICIAIS\n');
    inicial = executar_inicial();
    fprintf('\nCOLUNA 2: OTIMIZADO PARAMETROS AJUSTADOS\n');
    otimizado = executar_otimizado();
    
    f1 = figura_perfis(inicial, otimizado);
    f2 = figura_parametros(inicial, otimizado);
    pasta = criar_pasta_figuras();
    exportar_figura_artigo(f1, pasta, '01_Perfis_inicial_otimizado');
    exportar_figura_artigo(f2, pasta, '02_Parametros_inicial_otimizado');
    fprintf('\nFiguras exportadas para:\n%s\n', pasta);
end

function r = executar_inicial()
    % CONDI«’ES INICIAIS E PARAMETROS GLOBAIS
    Y0 =  [0.85, 33.33, 0, 0]; 
    tspan = [0 120];
    opcoes = odeset('NonNegative', 1:4);
    
    % parametros fixos 
    mu_max = 0.0100;
    Ks_fixo = 13.2442;

    % Rendimentos globais - com base nos dados experimentais 
    Y_X2S2 = 0.0306; % Biomassa de S. stipitis
    Y_P1S2 = 0.1503; % Etanol por S. stipitis
    Y_P2S2 = 0.0746; % Xilitol por S. stipitis
    
   
    % DEFINI«√O DAS REGRAS FUZZY 
 
    sub_baixo = [0.0000, 0.0000, 8.1642, 18.6430];
    sub_media = [8.1642, 18.6430, 20.6430, 31.3655];
    sub_alta  = [20.6430, 31.3655, 33.3300, 33.3300];
    
  
    mu_max_regras = [0.01053, 0.01053, 0.00567]; 
    Ks_regras     = [5.46477, 3.29749, 6.12391]; 
    

    % SIMULA«’ES
   
    
    % 1. SIMULA«√O DO MODELO FIXO
    [t_fixo, Y_fixo] = ode45(@(t,Y) edo_modelo_fixo(t, Y, mu_max, Ks_fixo, Y_X2S2, Y_P1S2, Y_P2S2), tspan, Y0, opcoes);

    % 2. SIMULA«√O DO MODELO FUZZY COMPLETO (Ks e mu_max variam)
    [t_fuzzy, Y_fuzzy] = ode45(@(t,Y) edo_modelo_fuzzy(t, Y, Y_X2S2, Y_P1S2, Y_P2S2, sub_baixo, sub_media, sub_alta, mu_max_regras, Ks_regras), tspan, Y0, opcoes);
    
    % 3. SIMULA«√O DO MODELO FUZZY PARCIAL (Apenas Ks varia, mu_max fixo)
    [t_fuzzy_Ks, Y_fuzzy_Ks] = ode45(@(t,Y) edo_modelo_fuzzy_Ks(t, Y, Y_X2S2, Y_P1S2, Y_P2S2, mu_max, sub_baixo, sub_media, sub_alta, Ks_regras), tspan, Y0, opcoes);

    % 4. SIMULA«√O DO MODELO FUZZY PARCIAL (Apenas mu_max varia, Ks fixo)
    [t_fuzzy_mu, Y_fuzzy_mu] = ode45(@(t,Y) edo_modelo_fuzzy_mu(t, Y, Y_X2S2, Y_P1S2, Y_P2S2, Ks_fixo, sub_baixo, sub_media, sub_alta, mu_max_regras), tspan, Y0, opcoes);

    % DADOS EXPERIMENTAIS REAIS
    t_exp  = [0; 24; 48; 72; 96; 120];
    X_exp  = [0.85; 1.00; 1.40; 1.44; 1.50; 1.69];
    S_exp  = [33.33; 31.67; 28.75; 19.65; 10.78; 5.85];
    P1_exp = [0; 0.39; 1.10; 2.40; 3.63; 4.13]; % Etanol
    P2_exp = [0; 0.37; 0.87; 1.58; 1.67; 2.05]; % Xilitol
    
 
    
    % --- Preparar Dados para Gr·fico 1: mu_max (modelo fuzzy parcial mu) ---
    mu_max_g1 = zeros(length(Y_fuzzy_mu(:,2)), 1);
    for i = 1:length(Y_fuzzy_mu(:,2))
        w_norm = obter_pesos_fuzzy(Y_fuzzy_mu(i,2), sub_baixo, sub_media, sub_alta);
        mu_max_g1(i) = sum(w_norm .* mu_max_regras);
    end

    % --- Preparar Dados para Gr·fico 2: Ks (modelo fuzzy parcial Ks) ---
    Ks_g2 = zeros(length(Y_fuzzy_Ks(:,2)), 1);
    for i = 1:length(Y_fuzzy_Ks(:,2))
        w_norm = obter_pesos_fuzzy(Y_fuzzy_Ks(i,2), sub_baixo, sub_media, sub_alta);
        Ks_g2(i) = sum(w_norm .* Ks_regras);
    end

    % --- Preparar Dados para Gr·ficos 3, 4 e 5: (modelo fuzzy completo) ---
    mu_max_g3 = zeros(length(Y_fuzzy(:,2)), 1);
    Ks_g4     = zeros(length(Y_fuzzy(:,2)), 1);
    mi_g5     = zeros(length(Y_fuzzy(:,2)), 1);
    for i = 1:length(Y_fuzzy(:,2))
        S_val = Y_fuzzy(i,2);
        X_val = Y_fuzzy(i,1);
        w_norm = obter_pesos_fuzzy(S_val, sub_baixo, sub_media, sub_alta);
        mu_max_g3(i) = sum(w_norm .* mu_max_regras);
        Ks_g4(i)     = sum(w_norm .* Ks_regras);
        % Calculo da taxa espefica de crescimento (mi Contois)
        mi_g5(i) = (mu_max_g3(i) * S_val) / (Ks_g4(i) * X_val + S_val + eps);
    end

    % TABELA DE VALID«√O CIN…TICA E ERROS ESTATISTICOS
  
    fprintf('\n==========================================================================================\n');
    fprintf('Tempo (h) | S (g/L) | X (g/L) |  Ks Fuzzy  | mi_max Fuzzy | mi_c (Contois) h^-1 \n');
    fprintf('==========================================================================================\n');
    
    for i = 1:length(t_exp)
        S_val = S_exp(i);
        X_val = X_exp(i);
        
        w_norm = obter_pesos_fuzzy(S_val, sub_baixo, sub_media, sub_alta);
        
        Ks_fuz = sum(w_norm .* Ks_regras);
        mum_fuz = sum(w_norm .* mu_max_regras);
        mu_c = (mum_fuz * S_val) / (Ks_fuz * X_val + S_val + eps);
        
        fprintf(' %8.2f | %7.2f | %7.2f | %10.4f | %12.4f | %19.4f \n',...
            t_exp(i), S_val, X_val, Ks_fuz, mum_fuz, mu_c);
    end
    fprintf('==========================================================================================\n\n');
    
    % CALCULO DE ERRO ESTATISTICO (RMSE ABSOLUTO)
    Y_exp_matriz = [X_exp, S_exp, P1_exp, P2_exp];
    
    Y_fixo_int = interp1(t_fixo, Y_fixo, t_exp);
    Y_fuz_int  = interp1(t_fuzzy, Y_fuzzy, t_exp);
    Y_fuz_Ks_int = interp1(t_fuzzy_Ks, Y_fuzzy_Ks, t_exp);
    Y_fuz_mu_int = interp1(t_fuzzy_mu, Y_fuzzy_mu, t_exp);
    
    calc_rmse = @(sim, exp) sqrt(mean((sim - exp).^2, 1));
    
    rmse_fixo = calc_rmse(Y_fixo_int, Y_exp_matriz);
    rmse_fuz  = calc_rmse(Y_fuz_int, Y_exp_matriz);
    rmse_Ks   = calc_rmse(Y_fuz_Ks_int, Y_exp_matriz);
    rmse_mu   = calc_rmse(Y_fuz_mu_int, Y_exp_matriz);
    
    fprintf('\n==========================================================================================\n');
    fprintf('   C√?LCULO DE ERRO (RMSE) - Valores em g/L (Quanto menor, melhor)\n');
    fprintf('==========================================================================================\n');
    fprintf('Modelo         | Biomassa (X) | Xilose (S)   | Etanol (P1) | Xilitol (P2) | ERRO GLOBAL\n');
    fprintf('------------------------------------------------------------------------------------------\n');
    fprintf('Fixo           | %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', rmse_fixo, mean(rmse_fixo));
    fprintf('Fuzzy Completo | %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', rmse_fuz, mean(rmse_fuz));
    fprintf('Fuzzy s√≥ K_s   | %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', rmse_Ks, mean(rmse_Ks));
    fprintf('Fuzzy s√≥ mi_max| %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', rmse_mu, mean(rmse_mu));
    fprintf('==========================================================================================\n\n');
    
    % CALCULO DE ERRO NORMALIZADO (NRMSE %) - Baseado na amplitude (Max-Min)
    % Calculo da amplitude (Range) dos dados experimentais (Max - Min)
    range_exp = max(Y_exp_matriz, [], 1) - min(Y_exp_matriz, [], 1);
    range_exp(range_exp == 0) = eps; % Tratamento mat para evitar divis√£o por zero
    
    % Calculo do NRMSE (%)
    nrmse_fixo = (rmse_fixo ./ range_exp) * 100;
    nrmse_fuz  = (rmse_fuz  ./ range_exp) * 100;
    nrmse_Ks   = (rmse_Ks   ./ range_exp) * 100;
    nrmse_mu   = (rmse_mu   ./ range_exp) * 100;
    
    fprintf('\n==========================================================================================\n');
    fprintf('   C√?LCULO DE ERRO NORMALIZADO (NRMSE %%) - Baseado na amplitude (Max-Min)\n');
    fprintf('==========================================================================================\n');
    fprintf('Modelo         | Biomassa (X) | Xilose (S)   | Etanol (P1) | Xilitol (P2) | GLOBAL\n');
    fprintf('------------------------------------------------------------------------------------------\n');
    fprintf('Fixo           | %11.2f%% | %11.2f%% | %10.2f%% | %11.2f%% | %10.2f%%\n', nrmse_fixo, mean(nrmse_fixo));
    fprintf('Fuzzy Completo | %11.2f%% | %11.2f%% | %10.2f%% | %11.2f%% | %10.2f%%\n', nrmse_fuz,  mean(nrmse_fuz));
    fprintf('Fuzzy s√≥ K_s   | %11.2f%% | %11.2f%% | %10.2f%% | %11.2f%% | %10.2f%%\n', nrmse_Ks,   mean(nrmse_Ks));
    fprintf('Fuzzy s√≥ mi_max| %11.2f%% | %11.2f%% | %10.2f%% | %11.2f%% | %10.2f%%\n', nrmse_mu,   mean(nrmse_mu));
    fprintf('==========================================================================================\n\n');

    % CALCULO DO COEFICIENTE DE DETERMINA«√O (R≤)
    calc_r2 = @(sim, exp) 1 - (sum((exp - sim).^2, 1) ./ sum((exp - repmat(mean(exp, 1), size(exp, 1), 1)).^2, 1));
    
    r2_fixo = calc_r2(Y_fixo_int, Y_exp_matriz);
    r2_fuz  = calc_r2(Y_fuz_int, Y_exp_matriz);
    r2_Ks   = calc_r2(Y_fuz_Ks_int, Y_exp_matriz);
    r2_mu   = calc_r2(Y_fuz_mu_int, Y_exp_matriz);
    
    fprintf('\n==========================================================================================\n');
    fprintf('   C√?LCULO DE R≤ - VariaÁ„o Explicada (Quanto mais prÛximo de 1.0, melhor)\n');
    fprintf('==========================================================================================\n');
    fprintf('Modelo         | Biomassa (X) | Xilose (S)   | Etanol (P1) | Xilitol (P2) | M…DIA GLOBAL\n');
    fprintf('------------------------------------------------------------------------------------------\n');
    fprintf('Fixo           | %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', r2_fixo, mean(r2_fixo));
    fprintf('Fuzzy Completo | %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', r2_fuz, mean(r2_fuz));
    fprintf('Fuzzy s√≥ K_s   | %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', r2_Ks, mean(r2_Ks));
    fprintf('Fuzzy s√≥ mi_max| %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', r2_mu, mean(r2_mu));
    fprintf('==========================================================================================\n\n');

    % MODIFICADO: RESULTADOS RETORNADOS PARA A COMPARACAO EM DUAS COLUNAS.
    r.t = {t_fixo, t_fuzzy, t_fuzzy_Ks, t_fuzzy_mu};
    r.Y = {Y_fixo, Y_fuzzy, Y_fuzzy_Ks, Y_fuzzy_mu};
    r.t_exp = t_exp;
    r.Y_exp = Y_exp_matriz;
    r.S_param = {Y_fuzzy_mu(:,2), Y_fuzzy_Ks(:,2), ...
                 Y_fuzzy(:,2), Y_fuzzy(:,2), Y_fuzzy(:,2)};
    r.param = {mu_max_g1, Ks_g2, mu_max_g3, Ks_g4, mi_g5};

end


function r = executar_otimizado()
    % CONDI«’ES INICIAIS E PARAMETROS GLOBAIS
    Y0 =  [0.85, 33.33, 0, 0]; 
    tspan = [0 120];
    opcoes = odeset('NonNegative', 1:4);
    
    % Parametros Fixos 
    mu_max = 0.0081;
    Ks_fixo = 4.7107;

    % Rendimentos globais - otimizados
    Y_X2S2 = 0.0349; % Biomassa 
    Y_P1S2 = 0.1597; % Etanol 
    Y_P2S2 = 0.0841; % Xilitol
    
 
    % DEFINI«√O DAS REGRAS FUZZY 
    
    sub_baixo = [0.0000, 0.0000, 8.1642, 18.6430];
    sub_media = [8.1642, 18.6430, 20.6430, 31.3655];
    sub_alta  = [20.6430, 31.3655, 33.3300, 33.3300];
 
    mu_max_regras = [0.010006, 0.012723, 0.007000]; 
    Ks_regras     = [9.270962, 9.270989, 17.217456]; 
    

    % SIMULA«’ES

    
    % 1. SIMULA«√O DO MODELO FIXO
    [t_fixo, Y_fixo] = ode45(@(t,Y) edo_modelo_fixo(t, Y, mu_max, Ks_fixo, Y_X2S2, Y_P1S2, Y_P2S2), tspan, Y0, opcoes);

    % 2. SIMULA«√O DO MODELO FUZZY COMPLETO (Ks e mu_max variam)
    [t_fuzzy, Y_fuzzy] = ode45(@(t,Y) edo_modelo_fuzzy(t, Y, Y_X2S2, Y_P1S2, Y_P2S2, sub_baixo, sub_media, sub_alta, mu_max_regras, Ks_regras), tspan, Y0, opcoes);
    
    % 3. SIMULA«√O DO MODELO FUZZY PARCIAL (Apenas Ks varia, mu_max fixo)
    [t_fuzzy_Ks, Y_fuzzy_Ks] = ode45(@(t,Y) edo_modelo_fuzzy_Ks(t, Y, Y_X2S2, Y_P1S2, Y_P2S2, mu_max, sub_baixo, sub_media, sub_alta, Ks_regras), tspan, Y0, opcoes);

    % 4. SIMULA«√O DO MODELO FUZZY PARCIAL (Apenas mu_max varia, Ks fixo)
    [t_fuzzy_mu, Y_fuzzy_mu] = ode45(@(t,Y) edo_modelo_fuzzy_mu(t, Y, Y_X2S2, Y_P1S2, Y_P2S2, Ks_fixo, sub_baixo, sub_media, sub_alta, mu_max_regras), tspan, Y0, opcoes);

    % DADOS EXPERIMENTAIS REAIS
    t_exp  = [0; 24; 48; 72; 96; 120];
    X_exp  = [0.85; 1.00; 1.40; 1.44; 1.50; 1.69];
    S_exp  = [33.33; 31.67; 28.75; 19.65; 10.78; 5.85];
    P1_exp = [0; 0.39; 1.10; 2.40; 3.63; 4.13]; % Etanol
    P2_exp = [0; 0.37; 0.87; 1.58; 1.67; 2.05]; % Xilitol
    
 
  
    % --- Preparar Dados para Gr·fico 1: mu_max (modelo fuzzy parcial mu) ---
    mu_max_g1 = zeros(length(Y_fuzzy_mu(:,2)), 1);
    for i = 1:length(Y_fuzzy_mu(:,2))
        w_norm = obter_pesos_fuzzy(Y_fuzzy_mu(i,2), sub_baixo, sub_media, sub_alta);
        mu_max_g1(i) = sum(w_norm .* mu_max_regras);
    end

    % --- Preparar Dados para Gr·fico 2: Ks (modelo fuzzy parcial Ks) ---
    Ks_g2 = zeros(length(Y_fuzzy_Ks(:,2)), 1);
    for i = 1:length(Y_fuzzy_Ks(:,2))
        w_norm = obter_pesos_fuzzy(Y_fuzzy_Ks(i,2), sub_baixo, sub_media, sub_alta);
        Ks_g2(i) = sum(w_norm .* Ks_regras);
    end

    % --- Preparar Dados para Gr·ficos 3, 4 e 5: (modelo fuzzy completo) ---
    mu_max_g3 = zeros(length(Y_fuzzy(:,2)), 1);
    Ks_g4     = zeros(length(Y_fuzzy(:,2)), 1);
    mi_g5     = zeros(length(Y_fuzzy(:,2)), 1);
    for i = 1:length(Y_fuzzy(:,2))
        S_val = Y_fuzzy(i,2);
        X_val = Y_fuzzy(i,1);
        w_norm = obter_pesos_fuzzy(S_val, sub_baixo, sub_media, sub_alta);
        mu_max_g3(i) = sum(w_norm .* mu_max_regras);
        Ks_g4(i)     = sum(w_norm .* Ks_regras);
        % Calculo da taxa especifica de crescimento (mi Contois)
        mi_g5(i) = (mu_max_g3(i) * S_val) / (Ks_g4(i) * X_val + S_val + eps);
    end

    % TABELA DE VALIDA«√O CIN…TICA E ERROS ESTATISTICOS
  
    fprintf('\n==========================================================================================\n');
    fprintf('Tempo (h) | S (g/L) | X (g/L) |  Ks Fuzzy  | mi_max Fuzzy | mi_c (Contois) h^-1 \n');
    fprintf('==========================================================================================\n');
    
    for i = 1:length(t_exp)
        S_val = S_exp(i);
        X_val = X_exp(i);
        
        w_norm = obter_pesos_fuzzy(S_val, sub_baixo, sub_media, sub_alta);
        
        Ks_fuz = sum(w_norm .* Ks_regras);
        mum_fuz = sum(w_norm .* mu_max_regras);
        mu_c = (mum_fuz * S_val) / (Ks_fuz * X_val + S_val + eps);
        
        fprintf(' %8.2f | %7.2f | %7.2f | %10.4f | %12.4f | %19.4f \n',...
            t_exp(i), S_val, X_val, Ks_fuz, mum_fuz, mu_c);
    end
    fprintf('==========================================================================================\n\n');
    
    % CALCULO DE ERRO ESTATISTICO (RMSE)
    Y_exp_matriz = [X_exp, S_exp, P1_exp, P2_exp];
    
    Y_fixo_int = interp1(t_fixo, Y_fixo, t_exp);
    Y_fuz_int  = interp1(t_fuzzy, Y_fuzzy, t_exp);
    Y_fuz_Ks_int = interp1(t_fuzzy_Ks, Y_fuzzy_Ks, t_exp);
    Y_fuz_mu_int = interp1(t_fuzzy_mu, Y_fuzzy_mu, t_exp);
    
    calc_rmse = @(sim, exp) sqrt(mean((sim - exp).^2, 1));
    
    rmse_fixo = calc_rmse(Y_fixo_int, Y_exp_matriz);
    rmse_fuz  = calc_rmse(Y_fuz_int, Y_exp_matriz);
    rmse_Ks   = calc_rmse(Y_fuz_Ks_int, Y_exp_matriz);
    rmse_mu   = calc_rmse(Y_fuz_mu_int, Y_exp_matriz);
    
    fprintf('\n==========================================================================================\n');
    fprintf('   C√?LCULO DE ERRO (RMSE) - Valores em g/L (Quanto menor, melhor)\n');
    fprintf('==========================================================================================\n');
    fprintf('Modelo         | Biomassa (X) | Xilose (S)   | Etanol (P1) | Xilitol (P2) | ERRO GLOBAL\n');
    fprintf('------------------------------------------------------------------------------------------\n');
    fprintf('Fixo           | %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', rmse_fixo, mean(rmse_fixo));
    fprintf('Fuzzy Completo | %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', rmse_fuz, mean(rmse_fuz));
    fprintf('Fuzzy s√≥ K_s   | %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', rmse_Ks, mean(rmse_Ks));
    fprintf('Fuzzy s√≥ mi_max| %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', rmse_mu, mean(rmse_mu));
    fprintf('==========================================================================================\n\n');


    % CALCULO DE ERRO NORMALIZADO (NRMSE %) - Baseado na amplitude (Max-Min)
    % Calculo da amplitude (Range) dos dados experimentais (Max - Min)
    range_exp = max(Y_exp_matriz, [], 1) - min(Y_exp_matriz, [], 1);
    range_exp(range_exp == 0) = eps; % Tratamento matem√°tico para evitar divis√£o por zero
    
    % Calculo do NRMSE (%)
    nrmse_fixo = (rmse_fixo ./ range_exp) * 100;
    nrmse_fuz  = (rmse_fuz  ./ range_exp) * 100;
    nrmse_Ks   = (rmse_Ks   ./ range_exp) * 100;
    nrmse_mu   = (rmse_mu   ./ range_exp) * 100;
    
    fprintf('\n==========================================================================================\n');
    fprintf('   C√?LCULO DE ERRO NORMALIZADO (NRMSE %%) - Baseado na amplitude (Max-Min)\n');
    fprintf('==========================================================================================\n');
    fprintf('Modelo         | Biomassa (X) | Xilose (S)   | Etanol (P1) | Xilitol (P2) | GLOBAL\n');
    fprintf('------------------------------------------------------------------------------------------\n');
    fprintf('Fixo           | %11.2f%% | %11.2f%% | %10.2f%% | %11.2f%% | %10.2f%%\n', nrmse_fixo, mean(nrmse_fixo));
    fprintf('Fuzzy Completo | %11.2f%% | %11.2f%% | %10.2f%% | %11.2f%% | %10.2f%%\n', nrmse_fuz,  mean(nrmse_fuz));
    fprintf('Fuzzy s√≥ K_s   | %11.2f%% | %11.2f%% | %10.2f%% | %11.2f%% | %10.2f%%\n', nrmse_Ks,   mean(nrmse_Ks));
    fprintf('Fuzzy s√≥ mi_max| %11.2f%% | %11.2f%% | %10.2f%% | %11.2f%% | %10.2f%%\n', nrmse_mu,   mean(nrmse_mu));
    fprintf('==========================================================================================\n\n');
    
    % CALCULO DO COEFICIENTE DE DETERMINA«√O (R≤)
    calc_r2 = @(sim, exp) 1 - (sum((exp - sim).^2, 1) ./ sum((exp - repmat(mean(exp, 1), size(exp, 1), 1)).^2, 1));
    
    r2_fixo = calc_r2(Y_fixo_int, Y_exp_matriz);
    r2_fuz  = calc_r2(Y_fuz_int, Y_exp_matriz);
    r2_Ks   = calc_r2(Y_fuz_Ks_int, Y_exp_matriz);
    r2_mu   = calc_r2(Y_fuz_mu_int, Y_exp_matriz);
    
    fprintf('\n==========================================================================================\n');
    fprintf('   C√?LCULO DE R¬≤ - VariaÁ„o Explicada (Quanto mais prÛximo de 1.0, melhor)\n');
    fprintf('==========================================================================================\n');
    fprintf('Modelo         | Biomassa (X) | Xilose (S)   | Etanol (P1) | Xilitol (P2) | M…DIA GLOBAL\n');
    fprintf('------------------------------------------------------------------------------------------\n');
    fprintf('Fixo           | %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', r2_fixo, mean(r2_fixo));
    fprintf('Fuzzy Completo | %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', r2_fuz, mean(r2_fuz));
    fprintf('Fuzzy s√≥ K_s   | %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', r2_Ks, mean(r2_Ks));
    fprintf('Fuzzy s√≥ mi_max| %12.4f | %12.4f | %11.4f | %12.4f | %11.4f\n', r2_mu, mean(r2_mu));
    fprintf('==========================================================================================\n\n');

   
    r.t = {t_fixo, t_fuzzy, t_fuzzy_Ks, t_fuzzy_mu};
    r.Y = {Y_fixo, Y_fuzzy, Y_fuzzy_Ks, Y_fuzzy_mu};
    r.t_exp = t_exp;
    r.Y_exp = Y_exp_matriz;
    r.S_param = {Y_fuzzy_mu(:,2), Y_fuzzy_Ks(:,2), ...
                 Y_fuzzy(:,2), Y_fuzzy(:,2), Y_fuzzy(:,2)};
    r.param = {mu_max_g1, Ks_g2, mu_max_g3, Ks_g4, mi_g5};

end


function dYdt = edo_modelo_fixo(t, Y, mu_max, Ks_fixo, Y_XS, Y_P1S, Y_P2S)
    X1 = Y(1); S1 = Y(2); 
    mu1 = (mu_max) * (S1 / (Ks_fixo * X1 + S1 + eps));
        
    dX1dt = mu1 * X1;
    dS1dt = -(dX1dt / Y_XS);
    dP1dt = (Y_P1S * (-dS1dt));
    dP2dt = (Y_P2S * (-dS1dt));
    dYdt = [dX1dt; dS1dt; dP1dt; dP2dt];
end

function dYdt = edo_modelo_fuzzy(t, Y, Y_XS, Y_P1S, Y_P2S, sub_baixo, sub_media, sub_alta, mu_max_regras, Ks_regras)
    X1 = Y(1); S1 = Y(2); 
    
    w_norm = obter_pesos_fuzzy(S1, sub_baixo, sub_media, sub_alta);
    
    Ks_fuzzy = sum(w_norm .* Ks_regras);
    mu_max_fuzzy = sum(w_norm .* mu_max_regras);
    
    mu_c = (mu_max_fuzzy * S1) / (Ks_fuzzy * X1 + S1 + eps);
    
    dX1dt = mu_c * X1;
    dS1dt = -(dX1dt / Y_XS);
    dP1dt = (Y_P1S * (-dS1dt));
    dP2dt = (Y_P2S * (-dS1dt));
    dYdt = [dX1dt; dS1dt; dP1dt; dP2dt];
end

function dYdt = edo_modelo_fuzzy_Ks(t, Y, Y_XS, Y_P1S, Y_P2S, mu_max_fixo, sub_baixo, sub_media, sub_alta, Ks_regras)
    X1 = Y(1); S1 = Y(2); 
    
    w_norm = obter_pesos_fuzzy(S1, sub_baixo, sub_media, sub_alta);
    
    Ks_fuzzy = sum(w_norm .* Ks_regras);
    mu_c = (mu_max_fixo * S1) / (Ks_fuzzy * X1 + S1 + eps);
    
    dX1dt = mu_c * X1;
    dS1dt = -(dX1dt / Y_XS);
    dP1dt = (Y_P1S * (-dS1dt));
    dP2dt = (Y_P2S * (-dS1dt));
    dYdt = [dX1dt; dS1dt; dP1dt; dP2dt];
end

function dYdt = edo_modelo_fuzzy_mu(t, Y, Y_XS, Y_P1S, Y_P2S, Ks_fixo, sub_baixo, sub_media, sub_alta, mu_max_regras)
    X1 = Y(1); S1 = Y(2); 
    
    w_norm = obter_pesos_fuzzy(S1, sub_baixo, sub_media, sub_alta);
    
    mu_max_fuzzy = sum(w_norm .* mu_max_regras);
    mu_c = (mu_max_fuzzy * S1) / (Ks_fixo * X1 + S1 + eps);
    
    dX1dt = mu_c * X1;
    dS1dt = -(dX1dt / Y_XS);
    dP1dt = (Y_P1S * (-dS1dt));
    dP2dt = (Y_P2S * (-dS1dt)); 
    dYdt = [dX1dt; dS1dt; dP1dt; dP2dt];
end

% FUN«OES DE FUZZIFICA«√O E PERTIN NCIA TRAPEZOIDAL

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

function fig = figura_perfis(inicial, otimizado)
    fig = nova_figura_artigo('Perfis: inicial e otimizado', 26, 38);
    resultados = {inicial, otimizado};
    nomes = {'Biomassa', 'Xilose', 'Etanol', 'Xilitol'};
    cores = [0 .30 .75; .80 .10 .10; 0 .50 .25; .49 .18 .56];
    estilos = {'-', '--', ':', '-.'};
    x = [.12 .61]; y = [.79 .58 .37 .16];
    cabecalhos_colunas(fig);
    for k = 1:4
        valores = inicial.Y_exp(:,k);
        for c = 1:2
            for j = 1:4
                valores = [valores; resultados{c}.Y{j}(:,k)];
            end
        end
        lim = limites_concentracao(valores);
        for c = 1:2
            pos = [x(c) y(k) .34 .125];
            ax = axes('Parent', fig, 'Units', 'normalized', 'Position', pos);
            aplicar_estilo_artigo(ax); hold(ax, 'on');
            r = resultados{c}; h = cell(1,5);
            for j = 1:4
                h{j} = plot(ax, r.t{j}, r.Y{j}(:,k), 'Color', cores(j,:), ...
                    'LineStyle', estilos{j}, 'LineWidth', 1.8);
            end
            h{5} = plot(ax, r.t_exp, r.Y_exp(:,k), 'ks', ...
                'LineStyle', 'none', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
            set(ax, 'XLim', [0 120], 'XTick', 0:24:120, 'YLim', lim);
            rotular(ax, sprintf('(%c) %s', char(96+2*k-2+c), nomes{k}), ...
                'Tempo (h)', 'ConcentraÁ„o (g L^{-1})');
            hold(ax, 'off');
        end
    end
   
    lgd = legend([h{:}], {'Modelo fixo', 'Fuzzy completo', ...
        'Fuzzy somente K_s', 'Fuzzy somente \mu_{max}', 'Dados experimentais'}, ...
        'Location', 'southoutside');
    formatar_legenda(lgd); drawnow;
    set(ax, 'Position', pos);
    lp = get(lgd, 'Position'); lp(1) = (1-lp(3))/2; lp(2) = .015;
    set(lgd, 'Position', lp); drawnow;
end

function fig = figura_parametros(inicial, otimizado)
    fig = nova_figura_artigo('Dinamica fuzzy: inicial e otimizado', 26, 44);
    resultados = {inicial, otimizado};
    titulos = {'\mu_{max}: fuzzy parcial', 'K_s: fuzzy parcial', ...
        '\mu_{max}: fuzzy completo', 'K_s: fuzzy completo', '\mu_c: fuzzy completo'};
 
    rotulos = {'\mu_{max} (h^{-1})', 'K_s (g_S g_X^{-1})', ...
        '\mu_{max} (h^{-1})', 'K_s (g_S g_X^{-1})', '\mu_c (h^{-1})'};
    cores = [.49 .18 .56; 0 .50 .25; .80 .10 .10; .80 .10 .10; 0 .50 .25];
    x = [.12 .61]; y = [.81 .63 .45 .27 .09];
    cabecalhos_colunas(fig);
    for k = 1:5
        valores = [inicial.param{k}; otimizado.param{k}];
     
        amplitude = max(valores)-min(valores);
        if amplitude == 0, amplitude = max(abs(valores(1))*.1, 1e-6); end
        lim = [min(valores)-.08*amplitude, max(valores)+.08*amplitude];
        for c = 1:2
            ax = axes('Parent', fig, 'Units', 'normalized', ...
                'Position', [x(c) y(k) .34 .105]);
            aplicar_estilo_artigo(ax); hold(ax, 'on');
            r = resultados{c};
            plot(ax, r.S_param{k}, r.param{k}, '-', 'Color', cores(k,:), 'LineWidth', 1.8);
            set(ax, 'XLim', [0 33.33], 'XTick', 0:5:30, 'YLim', lim);
            rotular(ax, sprintf('(%c) %s', char(96+2*k-2+c), titulos{k}), ...
                'Xilose (g L^{-1})', rotulos{k});
            hold(ax, 'off');
        end
    end
end

function cabecalhos_colunas(fig)
   
    textos = {'N„o otimizado', 'Otimizado'};
    x = [.12 .61];
    for c = 1:2
        annotation(fig, 'textbox', [x(c) .95 .34 .035], 'String', textos{c}, ...
            'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
            'FontName', 'Times New Roman', 'FontSize', 14, 'FontWeight', 'normal');
    end
end

function rotular(ax, titulo, texto_x, texto_y)
    title(ax, titulo, 'FontName', 'Times New Roman', 'FontSize', 14, ...
        'FontWeight', 'normal', 'Interpreter', 'tex');
    xlabel(ax, texto_x, 'FontName', 'Times New Roman', 'FontSize', 14, ...
        'FontWeight', 'normal', 'Interpreter', 'tex');
    ylabel(ax, texto_y, 'FontName', 'Times New Roman', 'FontSize', 14, ...
        'FontWeight', 'normal', 'Interpreter', 'tex');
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
    base = fullfile(raiz, ['Comparacao_Fuzzy_Stipitis_', datestr(now, 'yyyymmdd_HHMMSS')]);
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
