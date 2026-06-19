function results = run_matlab_simulations()
%RUN_MATLAB_SIMULATIONS Reproduce simulations for TwoPlayers.tex.
%
% The script solves the platform-enterprise replicator dynamics under
% static and adaptive subsidy mechanisms, saves paper figures, and writes
% numerical summaries to matlab_outputs/simulation_results.mat.

clc;
close all;

scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(scriptDir);
if isempty(projectRoot)
    projectRoot = pwd;
end

outDir = fullfile(projectRoot, 'matlab_outputs');
figDir = fullfile(projectRoot, 'figures');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
if ~exist(figDir, 'dir')
    mkdir(figDir);
end

initials = [
    0.10 0.90
    0.30 0.80
    0.90 0.40
    0.50 0.50
    0.90 0.80
    0.80 0.10
    0.60 0.90
];

tspan = [0 60];
opts = odeset('RelTol', 1e-9, 'AbsTol', 1e-11);

results = struct();

% Scenario 1: low-efficiency trap E1(0,0)
p1 = struct('Ce', 10, 'R', 5, 'F', 3, 'S', 1, 'Cg', 4);
results.scenario1 = simulate_many(@(t,z) rhs_static(t, z, p1), tspan, initials, opts);
make_phase_static(p1, results.scenario1, initials, ...
    'Scenario 1: Convergence to E_1(0,0)', fullfile(outDir, 'fig1_matlab.png'), true);
copyfile(fullfile(outDir, 'fig1_matlab.png'), fullfile(figDir, 'fig1.png'));

% Scenario 2: static policy with interior center.
p2 = struct('Ce', 10, 'R', 5, 'F', 6, 'S', 4, 'Cg', 2);
p2.xstar = (p2.Ce - p2.R) / (p2.F + p2.S);
p2.ystar = (p2.F - p2.Cg) / (p2.F + p2.S);
results.scenario2 = simulate_many(@(t,z) rhs_static(t, z, p2), tspan, initials, opts);
make_phase_static(p2, results.scenario2, initials, ...
    sprintf('Cyclic dynamics around E_5(%.1f,%.1f)', p2.xstar, p2.ystar), ...
    fullfile(outDir, 'fig2_matlab.png'), false);
copyfile(fullfile(outDir, 'fig2_matlab.png'), fullfile(figDir, 'fig2.png'));

% Scenario 3: autonomous adoption E3(0,1)
p3 = struct('Ce', 3, 'R', 5, 'F', 6, 'S', 4, 'Cg', 2);
results.scenario3 = simulate_many(@(t,z) rhs_static(t, z, p3), tspan, initials, opts);
make_phase_static(p3, results.scenario3, initials, ...
    'Scenario 3: Convergence to E_3(0,1)', fullfile(outDir, 'fig3_matlab.png'), true);
copyfile(fullfile(outDir, 'fig3_matlab.png'), fullfile(figDir, 'fig3.png'));

% Adaptive subsidy feasibility figure.
base = struct('Ce', 10, 'R', 5, 'Cg', 2);
results.feasibility = make_feasibility_figure(base, fullfile(outDir, 'adaptiveSub_matlab.png'));
copyfile(fullfile(outDir, 'adaptiveSub_matlab.png'), fullfile(figDir, 'adaptiveSub.png'));

% Static versus adaptive comparison.
pa = struct('Ce', 10, 'R', 5, 'F', 6, 'S', 4, 'S0', 4, 'Cg', 2);
paAdaptive = adaptive_equilibrium(pa);
results.static_vs_adaptive.static = simulate_many(@(t,z) rhs_static(t, z, pa), tspan, initials, opts);
results.static_vs_adaptive.adaptive = simulate_many(@(t,z) rhs_adaptive(t, z, pa), tspan, initials, opts);
results.static_vs_adaptive.adaptive_equilibrium = paAdaptive;
make_comparison_figure(pa, results.static_vs_adaptive, initials, fullfile(outDir, 'fig4_1_matlab.png'));
copyfile(fullfile(outDir, 'fig4_1_matlab.png'), fullfile(figDir, 'fig4_1.png'));

% NEV-inspired adaptive subsidy trajectories for S0 in {3,5,8}.
nev = struct('Ce', 10, 'R', 5, 'F', 6, 'Cg', 2);
results.nev = make_nev_figure(nev, [3 5 8], [0.35 0.25], tspan, opts, fullfile(outDir, 'nev_subsidy_trajectories.png'));

% Dual-parameter sweep over S0 and F.
results.sweep = make_parameter_sweep(struct('Ce', 10, 'R', 5, 'Cg', 2), fullfile(outDir, 'parameter_sweep.png'));

% Initial-condition sensitivity under adaptive subsidy.
results.initial_conditions = make_initial_condition_figure(pa, initials, tspan, opts, fullfile(outDir, 'initial_conditions_adaptive.png'));

save(fullfile(outDir, 'simulation_results.mat'), 'results');

fprintf('MATLAB simulations completed. Output directory: %s\n', outDir);
fprintf('Scenario 2 static interior equilibrium: x*=%.4f, y*=%.4f\n', p2.xstar, p2.ystar);
fprintf('Adaptive equilibrium for S0=4: x*=%.4f, y*=%.4f, trace=%.4f, det=%.4f\n', ...
    paAdaptive.xstar, paAdaptive.ystar, paAdaptive.trace, paAdaptive.det);
end

function dz = rhs_static(~, z, p)
x = bound01(z(1));
y = bound01(z(2));
dx = x * (1 - x) * (p.F - p.Cg - y * (p.F + p.S));
dy = y * (1 - y) * (p.R - p.Ce + x * (p.F + p.S));
dz = [dx; dy];
end

function dz = rhs_adaptive(~, z, p)
x = bound01(z(1));
y = bound01(z(2));
sub = p.S0 * (1 - y);
dx = x * (1 - x) * (p.F - p.Cg - y * (p.F + sub));
dy = y * (1 - y) * (p.R - p.Ce + x * (p.F + sub));
dz = [dx; dy];
end

function v = bound01(v)
v = min(max(v, 0), 1);
end

function sims = simulate_many(rhs, tspan, initials, opts)
n = size(initials, 1);
sims = cell(n, 1);
for i = 1:n
    [t, z] = ode45(rhs, tspan, initials(i, :)', opts);
    z = min(max(z, 0), 1);
    sims{i} = struct('t', t, 'z', z);
end
end

function make_phase_static(p, sims, initials, ttl, filename, markBoundary)
fig = figure('Color', 'w', 'Position', [100 100 900 720]);
hold on;
[X, Y] = meshgrid(0.05:0.10:0.95, 0.05:0.10:0.95);
U = X .* (1 - X) .* (p.F - p.Cg - Y .* (p.F + p.S));
V = Y .* (1 - Y) .* (p.R - p.Ce + X .* (p.F + p.S));
L = sqrt(U.^2 + V.^2);
quiver(X, Y, U ./ L, V ./ L, 0.35, 'Color', [0.70 0.70 0.70], 'LineWidth', 1.0);

colors = lines(numel(sims));
for i = 1:numel(sims)
    z = sims{i}.z;
    plot(z(:, 1), z(:, 2), 'LineWidth', 2.8, 'Color', colors(i, :));
    plot(initials(i, 1), initials(i, 2), 'o', 'MarkerSize', 7, ...
        'MarkerFaceColor', colors(i, :), 'MarkerEdgeColor', 'k');
end

if isfield(p, 'xstar')
    plot(p.xstar, p.ystar, 'kp', 'MarkerFaceColor', [1 0.9 0], 'MarkerSize', 14);
    text(p.xstar + 0.02, p.ystar + 0.02, 'E_5', 'FontSize', 14, 'FontWeight', 'bold');
end
if markBoundary
    if p.F < p.Cg && p.R < p.Ce
        plot(0, 0, 'rp', 'MarkerFaceColor', 'r', 'MarkerSize', 18);
        text(0.04, 0.04, 'E_1(0,0)', 'Color', 'r', 'FontSize', 14, 'FontWeight', 'bold');
    elseif p.Ce < p.R
        plot(0, 1, 'rp', 'MarkerFaceColor', 'r', 'MarkerSize', 18);
        text(0.04, 0.94, 'E_3(0,1)', 'Color', 'r', 'FontSize', 14, 'FontWeight', 'bold');
    end
end

format_phase_axes(ttl);
exportgraphics(fig, filename, 'Resolution', 300);
close(fig);
end

function data = make_feasibility_figure(base, filename)
Fvals = linspace(0.5, 12, 250);
S0vals = linspace(0.5, 10, 250);
[F, S0] = meshgrid(Fvals, S0vals);
feasible = false(size(F));
traceMag = nan(size(F));

for k = 1:numel(F)
    p = struct('Ce', base.Ce, 'R', base.R, 'F', F(k), 'S0', S0(k), 'Cg', base.Cg);
    eq = adaptive_equilibrium(p);
    if eq.feasible
        feasible(k) = true;
        traceMag(k) = abs(eq.trace);
    end
end

fig = figure('Color', 'w', 'Position', [100 100 1100 520]);
tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

nexttile;
imagesc(Fvals, S0vals, feasible);
set(gca, 'YDir', 'normal');
colormap(gca, [0.82 0.82 0.82; 0.20 0.50 0.80]);
xlabel('F');
ylabel('S_0');
title('Feasibility Region');
hold on;
plot(6, 4, 'wo', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'MarkerSize', 7);

nexttile;
imagesc(Fvals, S0vals, traceMag);
set(gca, 'YDir', 'normal');
colormap(gca, parula);
colorbar;
xlabel('F');
ylabel('S_0');
title('|trace(J^A)|');
hold on;
plot(6, 4, 'wo', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'MarkerSize', 7);

sgtitle('Adaptive Subsidy Mechanism');
exportgraphics(fig, filename, 'Resolution', 300);
close(fig);

data = struct('Fvals', Fvals, 'S0vals', S0vals, 'feasible', feasible, 'traceMag', traceMag);
end

function make_comparison_figure(p, data, initials, filename)
fig = figure('Color', 'w', 'Position', [100 100 1200 520]);
tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

nexttile;
plot_trajectories(data.static, initials);
plot((p.Ce - p.R)/(p.F + p.S), (p.F - p.Cg)/(p.F + p.S), 'kp', ...
    'MarkerFaceColor', [1 0.9 0], 'MarkerSize', 14);
title('Static subsidy: persistent cycles');
format_phase_axes('');

nexttile;
plot_trajectories(data.adaptive, initials);
eq = data.adaptive_equilibrium;
plot(eq.xstar, eq.ystar, 'kp', 'MarkerFaceColor', [1 0.9 0], 'MarkerSize', 14);
title('Adaptive subsidy: damped convergence');
format_phase_axes('');

sgtitle('Static vs adaptive policy');
exportgraphics(fig, filename, 'Resolution', 300);
close(fig);
end

function out = make_nev_figure(base, S0vals, initial, tspan, opts, filename)
fig = figure('Color', 'w', 'Position', [100 100 980 620]);
hold on;
out = struct();
colors = lines(numel(S0vals));
for i = 1:numel(S0vals)
    p = base;
    p.S0 = S0vals(i);
    [t, z] = ode45(@(tt, zz) rhs_adaptive(tt, zz, p), tspan, initial(:), opts);
    eq = adaptive_equilibrium(p);
    out(i).S0 = S0vals(i); %#ok<AGROW>
    out(i).equilibrium = eq; %#ok<AGROW>
    out(i).t = t; %#ok<AGROW>
    out(i).z = z; %#ok<AGROW>
    plot(t, z(:, 2), '-', 'LineWidth', 2.5, 'Color', colors(i, :), ...
        'DisplayName', sprintf('y(t), S_0=%g', S0vals(i)));
    plot(t, z(:, 1), '--', 'LineWidth', 2.0, 'Color', colors(i, :), ...
        'DisplayName', sprintf('x(t), S_0=%g', S0vals(i)));
end
xlabel('Time');
ylabel('Strategy probability');
ylim([0 1]);
grid on;
box on;
legend('Location', 'best');
title('NEV-inspired adaptive subsidy trajectories');
exportgraphics(fig, filename, 'Resolution', 300);
close(fig);
end

function data = make_parameter_sweep(base, filename)
Fvals = linspace(1, 12, 180);
S0vals = linspace(0.5, 10, 180);
[F, S0] = meshgrid(Fvals, S0vals);
traceMag = nan(size(F));
xstar = nan(size(F));
ystar = nan(size(F));
for k = 1:numel(F)
    p = struct('Ce', base.Ce, 'R', base.R, 'F', F(k), 'S0', S0(k), 'Cg', base.Cg);
    eq = adaptive_equilibrium(p);
    if eq.feasible
        traceMag(k) = abs(eq.trace);
        xstar(k) = eq.xstar;
        ystar(k) = eq.ystar;
    end
end

fig = figure('Color', 'w', 'Position', [100 100 900 620]);
contourf(Fvals, S0vals, traceMag, 18, 'LineStyle', 'none');
colormap(parula);
colorbar;
xlabel('Penalty intensity F');
ylabel('Initial subsidy S_0');
title('Damping strength under dual-parameter sweep');
hold on;
plot(6, 4, 'wo', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'MarkerSize', 8);
exportgraphics(fig, filename, 'Resolution', 300);
close(fig);

data = struct('Fvals', Fvals, 'S0vals', S0vals, 'traceMag', traceMag, 'xstar', xstar, 'ystar', ystar);
end

function out = make_initial_condition_figure(p, initials, tspan, opts, filename)
fig = figure('Color', 'w', 'Position', [100 100 900 620]);
hold on;
eq = adaptive_equilibrium(p);
out = struct();
colors = lines(size(initials, 1));
for i = 1:size(initials, 1)
    [t, z] = ode45(@(tt, zz) rhs_adaptive(tt, zz, p), tspan, initials(i, :)', opts);
    dist = sqrt((z(:, 1) - eq.xstar).^2 + (z(:, 2) - eq.ystar).^2);
    out(i).initial = initials(i, :); %#ok<AGROW>
    out(i).t = t; %#ok<AGROW>
    out(i).distance = dist; %#ok<AGROW>
    plot(t, dist, 'LineWidth', 2.2, 'Color', colors(i, :), ...
        'DisplayName', sprintf('(%.1f, %.1f)', initials(i, 1), initials(i, 2)));
end
xlabel('Time');
ylabel('Distance to adaptive equilibrium');
grid on;
box on;
legend('Location', 'bestoutside');
title('Initial-condition sensitivity under adaptive subsidy');
exportgraphics(fig, filename, 'Resolution', 300);
close(fig);
end

function plot_trajectories(sims, initials)
hold on;
colors = lines(numel(sims));
for i = 1:numel(sims)
    z = sims{i}.z;
    plot(z(:, 1), z(:, 2), 'LineWidth', 2.4, 'Color', colors(i, :));
    plot(initials(i, 1), initials(i, 2), 'o', 'MarkerSize', 6, ...
        'MarkerFaceColor', colors(i, :), 'MarkerEdgeColor', 'k');
end
end

function format_phase_axes(ttl)
xlim([0 1]);
ylim([0 1]);
axis square;
grid on;
box on;
xlabel('Platform Active Governance Probability (x)');
ylabel('Enterprise Digital Transformation Probability (y)');
if ~isempty(ttl)
    title(ttl);
end
set(gca, 'FontSize', 12, 'LineWidth', 1.1);
end

function eq = adaptive_equilibrium(p)
eq = struct('feasible', false, 'xstar', NaN, 'ystar', NaN, 'trace', NaN, 'det', NaN);
if p.S0 <= 0
    return;
end
disc = (p.F + p.S0)^2 - 4 * p.S0 * (p.F - p.Cg);
if disc < 0
    return;
end
ystar = (p.F + p.S0 - sqrt(disc)) / (2 * p.S0);
xstar = (p.Ce - p.R) / (p.F + p.S0 * (1 - ystar));
traceVal = -xstar * p.S0 * ystar * (1 - ystar);
detVal = xstar * (1 - xstar) * ystar * (1 - ystar) * ...
    (p.F + p.S0 * (1 - 2 * ystar)) * (p.F + p.S0 * (1 - ystar));
eq.xstar = xstar;
eq.ystar = ystar;
eq.trace = traceVal;
eq.det = detVal;
eq.feasible = isfinite(xstar) && isfinite(ystar) && ...
    xstar > 0 && xstar < 1 && ystar > 0 && ystar < 1 && detVal > 0;
end
