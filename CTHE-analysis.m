%% ========================================================================
%  Theoretical Analysis of Multi-Tube Concentric Heat Exchangers
%  Constant Inner Volume Criterion (Criterion 1)
%  
%  Dimensions: D_o = 0.06 m, D_i_star = 0.02 m, L = 5 m
%  Fluid: Water (constant properties)
%  
%  Author: Senior Project
%  Date: 2026
% =========================================================================

clear; clc; close all;

%% ========================================================================
%  1. INPUT PARAMETERS
% =========================================================================

% Geometric parameters (updated)
D_o = 0.06;          % Outer tube diameter [m]
Di_star = 0.02;      % Baseline inner tube diameter [m]
L = 5.0;             % Heat exchanger length [m]

% Baseline inner area and volume
Ac_star = pi * Di_star * L;                     % [m^2]
V_star = (pi/4) * Di_star^2 * L;                % [m^3]

% Fluid properties (water at mean temperature)
rho = 998.2;         % Density [kg/m^3]
mu = 0.001003;       % Dynamic viscosity [Pa·s]
k = 0.600;           % Thermal conductivity [W/m·K]
Cp = 4182;           % Specific heat capacity [J/kg·K]
Pr = 7.0;            % Prandtl number [-]

% Inlet temperatures
T_h_in = 353;        % Hot fluid inlet temperature [K]
T_c_in = 283;        % Cold fluid inlet temperature [K]

% Reynolds number ranges
Re_c_star_values = [8000, 12000, 18000, 24000];
Re_h_star_values = [8000, 12000, 18000, 24000];

% Number of tubes configurations
n_values = [1, 2, 3];

% Pre-allocation for results storage
num_n = length(n_values);
num_Re_c = length(Re_c_star_values);
num_Re_h = length(Re_h_star_values);

% Structure to store results
results = struct();

%% ========================================================================
%  2. MAIN CALCULATION LOOP
% =========================================================================

fprintf('Starting calculations for %d cases...\n', num_n * num_Re_c * num_Re_h);

case_counter = 0;

for n_idx = 1:num_n
    n = n_values(n_idx);
    
    for Re_c_idx = 1:num_Re_c
        Re_c_star = Re_c_star_values(Re_c_idx);
        
        for Re_h_idx = 1:num_Re_h
            Re_h_star = Re_h_star_values(Re_h_idx);
            
            case_counter = case_counter + 1;
            
            %% -----------------------------------------------------------------
            %  STEP 1: Geometric Scaling (only for n > 1)
            % -----------------------------------------------------------------
            if n == 1
                Di = Di_star;
                Ac = Ac_star;
                A_ann = (pi/4) * (D_o^2 - Di_star^2);
                Dh = D_o - Di_star;  % Hydraulic diameter for annulus (single tube)
            else
                % Constant volume criterion: D_i = D_i_star / sqrt(n)
                Di = Di_star / sqrt(n);
                Ac = n * pi * Di * L;                    % Total cold-side area [m^2]
                A_ann = (pi/4) * (D_o^2 - n * Di^2);     % Annular flow area [m^2]
                Dh = (D_o^2 - n * Di^2) / (D_o + n * Di); % Annular hydraulic diameter [m]
            end
            
            %% -----------------------------------------------------------------
            %  STEP 2: Mass Flow Rates and Velocities
            % -----------------------------------------------------------------
            % Baseline mass flow rates (from Re definition)
            m_dot_c_star = (pi/4) * Di_star * mu * Re_c_star;      % [kg/s]
            m_dot_h_star = (pi/4) * (D_o + Di_star) * mu * Re_h_star; % [kg/s]
            
            % Multi-tube adjustments
            if n == 1
                m_dot_c = m_dot_c_star;
                m_dot_h = m_dot_h_star;
                V_c = m_dot_c / (rho * (pi/4) * Di^2);
                Re_c_tube = Re_c_star;
                V_h = m_dot_h / (rho * A_ann);
                Re_h = rho * V_h * Dh / mu;
            else
                % Cold side: total mass flow preserved, equally divided
                m_dot_c = m_dot_c_star;                         % Total cold mass flow [kg/s]
                m_dot_c_tube = m_dot_c_star / n;                 % Per tube [kg/s]
                V_c = m_dot_c_tube / (rho * (pi/4) * Di^2);      % Velocity per tube [m/s]
                Re_c_tube = Re_c_star / sqrt(n);                 % Per tube Re [-]
                
                % Hot side: mass flow unchanged
                m_dot_h = m_dot_h_star;
                V_h = m_dot_h / (rho * A_ann);                   % Annular velocity [m/s]
                Re_h = rho * V_h * Dh / mu;
            end
            
            %% -----------------------------------------------------------------
            %  STEP 3: Friction Factor (Gnielinski correlation)
            % -----------------------------------------------------------------
            if Re_c_tube > 4000
                f_c = (0.79 * log(Re_c_tube) - 1.64)^(-2);
            else
                f_c = 0.316 * Re_c_tube^(-0.25);  % Blasius for lower Re
            end
            
            if Re_h > 4000
                f_h = (0.79 * log(Re_h) - 1.64)^(-2);
            else
                f_h = 0.316 * Re_h^(-0.25);
            end
            
            %% -----------------------------------------------------------------
            %  STEP 4: Pressure Drop (Darcy-Weisbach)
            % -----------------------------------------------------------------
            % Cold side (per branch for n>1, but total pressure drop is same)
            delta_p_c = f_c * (L / Di) * (rho * V_c^2 / 2);
            
            % Hot side
            delta_p_h = f_h * (L / Dh) * (rho * V_h^2 / 2);
            
            %% -----------------------------------------------------------------
            %  STEP 5: Pumping Power
            % -----------------------------------------------------------------
            P_c = (m_dot_c / rho) * delta_p_c;    % Total cold pumping power [W]
            P_h = (m_dot_h / rho) * delta_p_h;    % Hot pumping power [W]
            P_total = P_c + P_h;                  % Total pumping power [W]
            
            %% -----------------------------------------------------------------
            %  STEP 6: Nusselt Numbers (Dittus-Boelter)
            % -----------------------------------------------------------------
            % Cold side: fluid being heated -> Pr exponent 0.4
            Nu_c = 0.023 * Re_c_tube^0.8 * Pr^0.4;
            
            % Hot side: fluid being cooled -> Pr exponent 0.3
            Nu_h = 0.023 * Re_h^0.8 * Pr^0.3;
            
            %% -----------------------------------------------------------------
            %  STEP 7: Heat Transfer Coefficients
            % -----------------------------------------------------------------
            h_c = Nu_c * k / Di;      % Cold side [W/m^2·K]
            h_h = Nu_h * k / Dh;      % Hot side [W/m^2·K]
            
            %% -----------------------------------------------------------------
            %  STEP 8: Overall Heat Transfer Coefficient (equal areas)
            % -----------------------------------------------------------------
            U = 1 / (1/h_c + 1/h_h);  % [W/m^2·K]
            
            %% -----------------------------------------------------------------
            %  STEP 9: ε-NTU Method
            % -----------------------------------------------------------------
            % Heat capacity rates
            C_c = m_dot_c * Cp;       % [W/K]
            C_h = m_dot_h * Cp;       % [W/K]
            C_min = min(C_c, C_h);
            C_max = max(C_c, C_h);
            C_r = C_min / C_max;
            
            % NTU
            NTU = U * Ac / C_min;
            
            % Effectiveness (counter-flow)
            if C_r < 1
                epsilon = (1 - exp(-NTU * (1 - C_r))) / (1 - C_r * exp(-NTU * (1 - C_r)));
            else
                epsilon = NTU / (1 + NTU);
            end
            
            % Heat transfer rate
            q_max = C_min * (T_h_in - T_c_in);
            q = epsilon * q_max;      % [W]
            
            %% -----------------------------------------------------------------
            %  STEP 10: Store Results
            % -----------------------------------------------------------------
            results(case_counter).n = n;
            results(case_counter).Re_c_star = Re_c_star;
            results(case_counter).Re_h_star = Re_h_star;
            results(case_counter).Di = Di;
            results(case_counter).Ac = Ac;
            results(case_counter).Dh = Dh;
            results(case_counter).Re_c_tube = Re_c_tube;
            results(case_counter).Re_h = Re_h;
            results(case_counter).f_c = f_c;
            results(case_counter).f_h = f_h;
            results(case_counter).delta_p_c = delta_p_c;
            results(case_counter).delta_p_h = delta_p_h;
            results(case_counter).P_c = P_c;
            results(case_counter).P_h = P_h;
            results(case_counter).P_total = P_total;
            results(case_counter).Nu_c = Nu_c;
            results(case_counter).Nu_h = Nu_h;
            results(case_counter).h_c = h_c;
            results(case_counter).h_h = h_h;
            results(case_counter).U = U;
            results(case_counter).NTU = NTU;
            results(case_counter).epsilon = epsilon;
            results(case_counter).q = q;
            
            % Progress indicator
            if mod(case_counter, 10) == 0
                fprintf('Completed %d of %d cases...\n', case_counter, num_n*num_Re_c*num_Re_h);
            end
        end
    end
end

fprintf('All %d cases completed.\n', case_counter);

%% ========================================================================
%  3. THERMAL PERFORMANCE FACTOR (TPF) CALCULATION
%  Iterative search for baseline operating point at same pumping power
% =========================================================================

fprintf('\nCalculating Thermal Performance Factors (this may take a moment)...\n');

% For each multi-tube case (n=2, n=3), find TPF
for idx = 1:length(results)
    n = results(idx).n;
    
    % Only calculate TPF for multi-tube cases (n=2, n=3)
    if n == 1
        results(idx).TPF = 1.0;  % Baseline TPF = 1
        results(idx).q_star_match = results(idx).q;
        results(idx).P_total_match = results(idx).P_total;
        continue;
    end
    
    P_target = results(idx).P_total;  % Pumping power to match
    
    % Search over baseline Re values to find matching pumping power
    Re_c_search = linspace(4000, 30000, 100);  % Search range
    Re_h_search = results(idx).Re_h_star;      % Keep hot Re fixed for TPF comparison
    
    P_star_array = zeros(size(Re_c_search));
    q_star_array = zeros(size(Re_c_search));
    
    for search_idx = 1:length(Re_c_search)
        Re_c_trial = Re_c_search(search_idx);
        Re_h_trial = Re_h_search;
        
        % Calculate baseline performance at trial Re
        [q_trial, P_trial] = baseline_performance(Re_c_trial, Re_h_trial, ...
            Di_star, D_o, L, rho, mu, k, Cp, Pr, T_h_in, T_c_in);
        
        P_star_array(search_idx) = P_trial;
        q_star_array(search_idx) = q_trial;
    end
    
    % Find closest match to target pumping power
    [~, min_idx] = min(abs(P_star_array - P_target));
    q_star_match = q_star_array(min_idx);
    P_star_match = P_star_array(min_idx);
    
    % Compute TPF
    TPF = results(idx).q / q_star_match;
    
    results(idx).TPF = TPF;
    results(idx).q_star_match = q_star_match;
    results(idx).P_total_match = P_star_match;
end

fprintf('TPF calculations completed.\n');

%% ========================================================================
%  4. EXPORT RESULTS TO EXCEL
% =========================================================================

% Convert results to table format
n_vec = [results.n]';
Re_c_vec = [results.Re_c_star]';
Re_h_vec = [results.Re_h_star]';
Di_vec = [results.Di]';
Ac_vec = [results.Ac]';
Dh_vec = [results.Dh]';
Re_c_tube_vec = [results.Re_c_tube]';
Re_h_vec_out = [results.Re_h]';
f_c_vec = [results.f_c]';
f_h_vec = [results.f_h]';
delta_p_c_vec = [results.delta_p_c]';
delta_p_h_vec = [results.delta_p_h]';
P_c_vec = [results.P_c]';
P_h_vec = [results.P_h]';
P_total_vec = [results.P_total]';
Nu_c_vec = [results.Nu_c]';
Nu_h_vec = [results.Nu_h]';
h_c_vec = [results.h_c]';
h_h_vec = [results.h_h]';
U_vec = [results.U]';
NTU_vec = [results.NTU]';
epsilon_vec = [results.epsilon]';
q_vec = [results.q]';
TPF_vec = [results.TPF]';
q_star_match_vec = [results.q_star_match]';

% Create table
T = table(n_vec, Re_c_vec, Re_h_vec, Di_vec, Ac_vec, Dh_vec, ...
    Re_c_tube_vec, Re_h_vec_out, f_c_vec, f_h_vec, ...
    delta_p_c_vec, delta_p_h_vec, P_c_vec, P_h_vec, P_total_vec, ...
    Nu_c_vec, Nu_h_vec, h_c_vec, h_h_vec, U_vec, ...
    NTU_vec, epsilon_vec, q_vec, TPF_vec, q_star_match_vec, ...
    'VariableNames', {'n', 'Re_c_star', 'Re_h_star', 'Di_m', 'Ac_m2', 'Dh_m', ...
    'Re_c_tube', 'Re_h', 'f_c', 'f_h', ...
    'delta_p_c_Pa', 'delta_p_h_Pa', 'P_c_W', 'P_h_W', 'P_total_W', ...
    'Nu_c', 'Nu_h', 'h_c_Wpm2K', 'h_h_Wpm2K', 'U_Wpm2K', ...
    'NTU', 'epsilon', 'q_W', 'TPF', 'q_star_match_W'});

% Write to Excel file
filename = 'Multi_Tube_CTHE_Results.xlsx';
writetable(T, filename, 'Sheet', 'Results');

fprintf('\nResults exported to %s\n', filename);

%% ========================================================================
%  5. GENERATE PLOTS
% =========================================================================

% Figure 1: Heat Transfer Rate vs Re_c_star for different n
figure(1);
clf;
hold on;
colors = {'b', 'r', 'g'};
markers = {'o', 's', '^'};

for n_idx = 1:num_n
    n_val = n_values(n_idx);
    mask = (n_vec == n_val) & (Re_h_vec == 24000);  % Fixed hot Re = 24000
    Re_c_plot = Re_c_vec(mask);
    q_plot = q_vec(mask);
    [Re_c_plot_sorted, sort_idx] = sort(Re_c_plot);
    q_plot_sorted = q_plot(sort_idx);
    plot(Re_c_plot_sorted, q_plot_sorted/1000, '-' + markers{n_idx}, ...
        'Color', colors{n_idx}, 'LineWidth', 1.5, 'MarkerSize', 8);
end
xlabel('Baseline Cold Reynolds Number Re_{c,*}', 'FontSize', 12);
ylabel('Heat Transfer Rate q (kW)', 'FontSize', 12);
title('Heat Transfer Rate vs Re_{c,*} (Re_{h,*} = 24000)', 'FontSize', 14);
legend('n = 1', 'n = 2', 'n = 3', 'Location', 'northwest');
grid on;
saveas(gcf, 'Figure1_HeatTransferRate.png');

% Figure 2: TPF vs Re_c_star for n=2 and n=3
figure(2);
clf;
hold on;

for n_idx = 2:num_n  % n=2 and n=3 only
    n_val = n_values(n_idx);
    for Re_h_val = [8000, 24000]
        mask = (n_vec == n_val) & (Re_h_vec == Re_h_val);
        Re_c_plot = Re_c_vec(mask);
        TPF_plot = TPF_vec(mask);
        [Re_c_plot_sorted, sort_idx] = sort(Re_c_plot);
        TPF_plot_sorted = TPF_plot(sort_idx);
        if Re_h_val == 8000
            line_style = '--';
            label = sprintf('n = %d, Re_{h,*} = 8000', n_val);
        else
            line_style = '-';
            label = sprintf('n = %d, Re_{h,*} = 24000', n_val);
        end
        plot(Re_c_plot_sorted, TPF_plot_sorted, line_style, ...
            'Color', colors{n_idx}, 'LineWidth', 1.5, 'Marker', markers{n_idx}, 'MarkerSize', 6);
    end
end
xlabel('Baseline Cold Reynolds Number Re_{c,*}', 'FontSize', 12);
ylabel('Thermal Performance Factor TPF (-)', 'FontSize', 12);
title('Thermal Performance Factor vs Re_{c,*}', 'FontSize', 14);
ylim([0.9, 1.6]);
yline(1, 'k--', 'TPF = 1');
legend('Location', 'southeast');
grid on;
saveas(gcf, 'Figure2_TPF.png');

% Figure 3: Pumping Power vs Re_c_star
figure(3);
clf;
hold on;

for n_idx = 1:num_n
    n_val = n_values(n_idx);
    mask = (n_vec == n_val) & (Re_h_vec == 24000);
    Re_c_plot = Re_c_vec(mask);
    P_plot = P_total_vec(mask);
    [Re_c_plot_sorted, sort_idx] = sort(Re_c_plot);
    P_plot_sorted = P_plot(sort_idx);
    plot(Re_c_plot_sorted, P_plot_sorted, '-o', 'Color', colors{n_idx}, ...
        'LineWidth', 1.5, 'MarkerSize', 6);
end
xlabel('Baseline Cold Reynolds Number Re_{c,*}', 'FontSize', 12);
ylabel('Total Pumping Power P_{total} (W)', 'FontSize', 12);
title('Pumping Power vs Re_{c,*} (Re_{h,*} = 24000)', 'FontSize', 14);
legend('n = 1', 'n = 2', 'n = 3', 'Location', 'northwest');
grid on;
saveas(gcf, 'Figure3_PumpingPower.png');

fprintf('\nPlots saved as PNG files.\n');
fprintf('\n=== ANALYSIS COMPLETE ===\n');

%% ========================================================================
%  HELPER FUNCTION: Baseline Single-Tube Performance
% =========================================================================

function [q, P_total] = baseline_performance(Re_c, Re_h, Di_star, D_o, L, ...
    rho, mu, k, Cp, Pr, T_h_in, T_c_in)
% This function calculates the heat transfer rate and pumping power for
% a single-tube (baseline) concentric heat exchanger at given Re values.

    % Geometry
    Di = Di_star;
    Ac = pi * Di * L;
    A_ann = (pi/4) * (D_o^2 - Di^2);
    Dh = D_o - Di;
    
    % Mass flow rates
    m_dot_c = (pi/4) * Di * mu * Re_c;
    m_dot_h = (pi/4) * (D_o + Di) * mu * Re_h;
    
    % Velocities
    V_c = m_dot_c / (rho * (pi/4) * Di^2);
    V_h = m_dot_h / (rho * A_ann);
    
    % Reynolds numbers (actually Re given, but compute for completeness)
    Re_h_actual = rho * V_h * Dh / mu;
    
    % Friction factors
    if Re_c > 4000
        f_c = (0.79 * log(Re_c) - 1.64)^(-2);
    else
        f_c = 0.316 * Re_c^(-0.25);
    end
    
    if Re_h_actual > 4000
        f_h = (0.79 * log(Re_h_actual) - 1.64)^(-2);
    else
        f_h = 0.316 * Re_h_actual^(-0.25);
    end
    
    % Pressure drops
    delta_p_c = f_c * (L / Di) * (rho * V_c^2 / 2);
    delta_p_h = f_h * (L / Dh) * (rho * V_h^2 / 2);
    
    % Pumping power
    P_total = (m_dot_c / rho) * delta_p_c + (m_dot_h / rho) * delta_p_h;
    
    % Nusselt numbers
    Nu_c = 0.023 * Re_c^0.8 * Pr^0.4;
    Nu_h = 0.023 * Re_h_actual^0.8 * Pr^0.3;
    
    % Heat transfer coefficients
    h_c = Nu_c * k / Di;
    h_h = Nu_h * k / Dh;
    
    % Overall U
    U = 1 / (1/h_c + 1/h_h);
    
    % ε-NTU
    C_c = m_dot_c * Cp;
    C_h = m_dot_h * Cp;
    C_min = min(C_c, C_h);
    C_max = max(C_c, C_h);
    C_r = C_min / C_max;
    
    NTU = U * Ac / C_min;
    
    if C_r < 1
        epsilon = (1 - exp(-NTU * (1 - C_r))) / (1 - C_r * exp(-NTU * (1 - C_r)));
    else
        epsilon = NTU / (1 + NTU);
    end
    
    q_max = C_min * (T_h_in - T_c_in);
    q = epsilon * q_max;
end

%% ========================================================================
%  END 
% =========================================================================