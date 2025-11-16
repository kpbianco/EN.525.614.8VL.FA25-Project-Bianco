function run_vehicle_doestack()
% RUN_VEHICLE_DOESTACK
% One-file, main-like pipeline that runs:
% Stage 5 (baseline) -> Stage 6 (IMM) -> Stage 7 (DOE) -> Stage 8
% (Iteration)
% No external dependencies. Saves DOE CSVs and prints/plots everything.

% ---------------- USER CONFIG (edit as needed) ----------------
OUTDIR = 'doe_out';              
DOE = struct( ...
  'vx_grid',        [20 25 30], ...
  'Rcorner_grid',   [120 159 220], ...
  'R_meas_scales',  [0.8 1.0 1.2], ...
  'Rlqr_scales',    [0.5 1.0 2.0], ...
  'sigma_xi_grid',  [0 0.005 0.01], ...
  'replications',   20, ...
  't0',             6.0, ...
  't1',             12.0);

% Run everything now
main_pipeline(DOE, OUTDIR);
end

% ==============================================================
%                       MAIN PIPELINE
% ==============================================================
function main_pipeline(doe, outdir)
fprintf('\n========== DRIVER-IN-LOOP: Full Pipeline ==========\n');

% Build base models
cfg = default_config();
cfg.t0 = doe.t0; cfg.t1 = doe.t1;
[modes, K] = build_models(cfg);

% ----- Stage 5: Baseline verification
fprintf('\n>> Stage 5: Baseline verification\n');
run_stage5_baseline(modes, K, cfg);

% ----- Stage 6: IMM integration demo (Dry->Damp at t0; Damp->Dry at t1)
fprintf('\n>> Stage 6: IMM controlled-switch demo\n');
run_stage6_imm(modes, K, cfg);

% ----- Stage 7: DOE execution → CSVs
fprintf('\n>> Stage 7: DOE execution → CSVs\n');
run_stage7_doe(doe, outdir);

% ----- Stage 8: analysis (CIs + sensitivity)
fprintf('\n>> Stage 8: analysis (CIs + sensitivity)\n');
run_stage8_gold(modes, K, cfg);

% ----- Stage 9: Model critique & iteration
fprintf('\n>> Stage 9: Model critique & iteration (bias-augmented IMM + stickier \\Pi)\n');
run_stage9_iteration(modes, K, cfg);

% pick a readable label for the run mode
if isfield(cfg,'aggressive') && cfg.aggressive
    mode_str = 'stressed';
else
    mode_str = 'conservative';
end

fprintf(['\nCONFIG: vx=%.0f m/s, R_c=%.0f m | Cf/Cr (kN/rad): dry=%.0f, damp=%.0f, wet=%.0f\n' ...
         '        R=[%.3f, %.3f, %.3f] (a_y, r, e_y), Qbase diag=[%g %g %g %g]*dt, Qscale=%s\n' ...
         '        LQR: Q=[8 4 0.5 0.5], R_lqr=%.2f | IMM Π(row-sticky): [%.2f %.2f %.2f; %.2f %.2f %.2f; %.2f %.2f %.2f]\n' ...
         '        Mode: %s\n'], ...
        cfg.vx, cfg.Rcorner, cfg.CfCr_dry/1e3, cfg.CfCr_damp/1e3, cfg.CfCr_wet/1e3, ...
        sqrt(diag(cfg.R)), sqrt(diag(cfg.Qbase./cfg.dt)), mat2str(cfg.Qscale_per_mode,3), ...
        cfg.R_lqr, cfg.Pi(1,:), cfg.Pi(2,:), cfg.Pi(3,:), mode_str);


fprintf('\n========== Pipeline complete. ==========\n');
end

% CONFIG
function cfg = default_config()
cfg.dt   = 0.01;
cfg.T    = 20.0;
cfg.t0   = 6.0;
cfg.t1   = 12.0;
cfg.vx   = 25.0;
cfg.Rcorner = 159.0;

% conservative real-world vs stressed-
cfg.aggressive = false;

% Vehicle params (gr86)
cfg.m  = 1270; cfg.Iz = 2200; cfg.af = 1.2; cfg.ar = 1.5;

% Axle cornering stiffness (gr86)
cfg.CfCr_dry  = 90e3;   % ≈45 kN/rad per tire (dry)
cfg.CfCr_damp = 70e3;  % ≈35 kN/rad per tire (damp)
cfg.CfCr_wet  = 40e3;    % ≈20 kN/rad per tire (wet)

% process noise (realistic IMU+DGPS/RTK middle ground)
cfg.R      = diag([0.15^2, 0.008^2, 0.10^2]);     % [a_y, r, e_y]
cfg.Qbase  = diag([1e-6, 1e-6, 2e-4, 1e-4]) * cfg.dt;
cfg.Qscale_per_mode = [1.00, 1.20, 1.40];         % Dry/Damp/Wet multipliers

% LQR (kept fixed to isolate estimation effects)
cfg.Q_lqr = diag([8.0, 4.0, 0.5, 0.5]);
cfg.R_lqr = 0.8;

% IMM Markov (moderately sticky)
cfg.Pi = [0.95 0.05 0.00;
          0.05 0.90 0.05;
          0.00 0.05 0.95];

%  Monte Carlo sizes
cfg.S_H1H2 = 60;   % seeds for H1/H2
cfg.S_H3   = 20;     % seeds per sigma point

% Driver jitter sweep + exceedance threshold
cfg.sigma_xi_grid = [0 0.005 0.01 0.02 0.03];
cfg.ey_max        = 0.20;

% Sensitivity grids 
cfg.R_meas_scales = [0.8 1.0 1.2];
cfg.Rlqr_scales   = [0.5 1.0 2.0];
cfg.vx_grid       = [20.0 25.0 30.0];

%  Stressed demo overrides 
if cfg.aggressive
    cfg.CfCr_damp    = 60e3;
    cfg.R            = diag([0.15^2, 0.008^2, 0.08^2]);
    cfg.sigma_xi_grid = [0 0.01 0.02 0.03 0.05];
    cfg.ey_max        = 0.15;
end
end

%  MODELS & CONTROLLER
function [modes, K] = build_models(cfg)
modes(1) = build_mode(cfg.vx,cfg.Rcorner,cfg.m,cfg.Iz,cfg.af,cfg.ar,cfg.CfCr_dry ,cfg.CfCr_dry ,cfg.dt);
modes(2) = build_mode(cfg.vx,cfg.Rcorner,cfg.m,cfg.Iz,cfg.af,cfg.ar,cfg.CfCr_damp,cfg.CfCr_damp,cfg.dt);
modes(3) = build_mode(cfg.vx,cfg.Rcorner,cfg.m,cfg.Iz,cfg.af,cfg.ar,cfg.CfCr_wet ,cfg.CfCr_wet ,cfg.dt);
K = discreteLQR_fallback(modes(1).Ad, modes(1).Bd, cfg.Q_lqr, cfg.R_lqr);
end

function m = build_mode(vx, Rcorner, mass, Iz, af, ar, Cf, Cr, dt)
kappa=1/Rcorner;
a31 = -(Cf+Cr)/(mass*vx);
a32 = (Cr*ar - Cf*af)/(mass*vx) - vx;
b3  =  Cf/mass;
a41 = (Cr*ar - Cf*af)/(Iz*vx);
a42 = -(Cf*af^2 + Cr*ar^2)/(Iz*vx);
b4  =  Cf*af/Iz;

Ac=[0 vx 1 0; 0 0 0 1; 0 0 a31 a32; 0 0 a41 a42];
Bc=[0;0;b3;b4]; gc=[0;-vx;0;0];

Hc=[0 0 a31 (a32+vx); 0 0 0 1; 1 0 0 0];
Dc=[b3;0;0];

n=4; m_in=1;
M=[Ac, Bc, gc; zeros(m_in+1, n+m_in+1)];
Md=expm(M*dt);
Ad=Md(1:n,1:n); Bd=Md(1:n,n+1:n+m_in); Gd=Md(1:n,n+m_in+1);

m=struct('Ad',Ad,'Bd',Bd,'Gd',Gd,'Hd',Hc,'Dd',Dc,'kappa',kappa);
end

function K = discreteLQR_fallback(Ad,Bd,Q,R)
if exist('dare','file')==2, [P,~,~]=dare(Ad,Bd,Q,R);
else
    P=Q;
    for i=1:1000
        Kt=(Bd'*P*Bd+R)\(Bd'*P*Ad);
        Pn=Ad'*P*Ad - Ad'*P*Bd*Kt + Q;
        if norm(Pn-P,'fro')<1e-9, P=Pn; break; end
        P=Pn;
    end
end
K=(Bd'*P*Bd+R)\(Bd'*P*Ad);
end

%STAGE 5 — BASELINE
function res5 = run_stage5_baseline(modes, K, cfg)
[Rmeas,Qproc] = deal(cfg.R, cfg.Qbase);
res = run_trial(modes, cfg.vx, 1/cfg.Rcorner, K, Rmeas, Qproc, cfg.Qscale_per_mode, ...
                cfg.Pi, cfg.dt, cfg.T, cfg.t0, cfg.t1, 0.0, 'singleKF');

chi2_hi=chi2inv_local(0.975,3); chi2_lo=chi2inv_local(0.025,3);
mask = res.t>=2.0;
inband = 100*mean(res.nis_IMM(mask)>=chi2_lo & res.nis_IMM(mask)<=chi2_hi);

fprintf('\n=== Stage 5 Baseline Summary ===\n');
fprintf('NIS 95%% band [%.3f, %.3f]; in-band after 2s: %.1f%%\n', chi2_lo, chi2_hi, inband);
fprintf('RMS e_y: %.3f m; RMS delta: %.3f rad\n', rms(res.ey_true(mask)), rms(res.delta(mask)));

figure('Name','Baseline states','Color','w');
subplot(2,1,1);
plot(res.t,res.ey_true,'b-',res.t,res.ey_hat_IMM,'r--','LineWidth',1.1); grid on;
ylabel('e_y [m]'); legend('true','est'); title('Lateral path error');
subplot(2,1,2);
plot(res.t,res.r_true,'b-',res.t,res.r_hat_IMM,'r--','LineWidth',1.1); grid on;
yline(cfg.vx*(1/cfg.Rcorner),'k:','r_{ref}','LabelHorizontalAlignment','left');
ylabel('r [rad/s]'); xlabel('time [s]'); legend('true','est'); title('Yaw rate');

res5 = res;
end

%  STAGE 6 — IMM INTEGRATION
function res6 = run_stage6_imm(modes, K, cfg)
[Rmeas,Qproc] = deal(cfg.R, cfg.Qbase);
res = run_trial(modes, cfg.vx, 1/cfg.Rcorner, K, Rmeas, Qproc, cfg.Qscale_per_mode, ...
                cfg.Pi, cfg.dt, cfg.T, cfg.t0, cfg.t1, 0.0, 'compareKF');

chi2_hi=chi2inv_local(0.975,3);
win0 = res.t>=cfg.t0 & res.t<=cfg.t0+2.0;
win1 = res.t>=cfg.t1 & res.t<=cfg.t1+2.0;

AIE_r_IMM0  = sum(abs(res.r_hat_IMM(win0)-res.r_true(win0))*cfg.dt);
AIE_r_KF0   = sum(abs(res.r_hat_KF(win0) -res.r_true(win0))*cfg.dt);
AIE_ey_IMM0 = sum(abs(res.ey_hat_IMM(win0)-res.ey_true(win0))*cfg.dt);
AIE_ey_KF0  = sum(abs(res.ey_hat_KF(win0) -res.ey_true(win0))*cfg.dt);

AOT_IMM0 = sum(max(0,res.nis_IMM(win0)/chi2_hi - 1))*cfg.dt;
AOT_KF0  = sum(max(0,res.nis_KF(win0) /chi2_hi - 1))*cfg.dt;

fprintf('\n=== Stage 6 IMM vs KF (Dry->Damp window) ===\n');
fprintf('AIE r: IMM=%.4f vs KF=%.4f (Δ=%.1f%%)\n', AIE_r_IMM0, AIE_r_KF0, 100*(1-AIE_r_IMM0/AIE_r_KF0));
fprintf('AIE e_y: IMM=%.4f vs KF=%.4f (Δ=%.1f%%)\n', AIE_ey_IMM0, AIE_ey_KF0, 100*(1-AIE_ey_IMM0/AIE_ey_KF0));
fprintf('AOT φ>1: IMM=%.3fs vs KF=%.3fs\n', AOT_IMM0, AOT_KF0);

figure('Name','IMM Mode Probabilities','Color','w');
plot(res.t,res.mu_log,'LineWidth',1.1); grid on; hold on;
yline(0.9,'k:','0.9'); xline(cfg.t0,'k:'); xline(cfg.t1,'k:');
xlabel('time [s]'); ylabel('P(mode)'); legend('Dry','Damp','Wet');

figure('Name','State Transients','Color','w');
subplot(2,1,1);
plot(res.t,res.r_true,'k-',res.t,res.r_hat_IMM,'b-',res.t,res.r_hat_KF,'r--','LineWidth',1.1);
yline(cfg.vx*(1/cfg.Rcorner),'k:','r_{ref}','LabelHorizontalAlignment','left');
xline(cfg.t0,'k:'); xline(cfg.t1,'k:'); grid on; ylabel('r [rad/s]'); legend('true','IMM','KF(dry)');
subplot(2,1,2);
plot(res.t,res.ey_true,'k-',res.t,res.ey_hat_IMM,'b-',res.t,res.ey_hat_KF,'r--','LineWidth',1.1);
xline(cfg.t0,'k:'); xline(cfg.t1,'k:'); grid on; ylabel('e_y [m]'); xlabel('time [s]'); legend('true','IMM','KF(dry)');

figure('Name','NIS','Color','w');
plot(res.t,res.nis_IMM,'b-',res.t,res.nis_KF,'r--','LineWidth',1.0); hold on;
yline(chi2_hi,'k:','\chi^2_{0.975}'); xline(cfg.t0,'k:'); xline(cfg.t1,'k:'); grid on; ylabel('NIS'); xlabel('time [s]');
legend('IMM (proxy)','KF(dry)');

res6 = res;
end

% STAGE 7 — DOE EXECUTION → CSVs
function run_stage7_doe(doe, outdir)
if nargin<2, outdir = 'doe_out'; end
if ~exist(outdir,'dir'), mkdir(outdir); end

cfg = default_config(); cfg.t0 = doe.t0; cfg.t1 = doe.t1;

masterRows = [];
cell_id = 0;

for vx = doe.vx_grid
  for Rc = doe.Rcorner_grid
    cfg.vx = vx; cfg.Rcorner = Rc;
    [modes_base, ~] = build_models(cfg);

    for sR = doe.R_meas_scales
      for sRl = doe.Rlqr_scales
        K = discreteLQR_fallback(modes_base(1).Ad, modes_base(1).Bd, cfg.Q_lqr, sRl*cfg.R_lqr);

        for sxi = doe.sigma_xi_grid
          cell_id = cell_id + 1;
          rawRows = [];
          aot0_kf = zeros(doe.replications,1);
          aot1_kf = zeros(doe.replications,1);

          for r = 1:doe.replications
            rng(10^5 + 1000*cell_id + r);
            Rcell = sR * cfg.R;

            res = run_trial( ...
              modes_base, cfg.vx, 1/cfg.Rcorner, K, Rcell, cfg.Qbase, cfg.Qscale_per_mode, ...
              cfg.Pi, cfg.dt, cfg.T, cfg.t0, cfg.t1, sxi, 'compareKF');

            chi2_hi = chi2inv_local(0.975,3); chi2_lo = chi2inv_local(0.025,3);
            steady = (res.t>=2.0 & res.t<=cfg.t0-0.5) | (res.t>=cfg.t0+2.0 & res.t<=cfg.t1-0.5) | (res.t>=cfg.t1+2.0);
            Y1_inband = 100*mean(res.nis_IMM(steady) >= chi2_lo & res.nis_IMM(steady) <= chi2_hi);

            phi_IMM = res.nis_IMM/chi2_hi; phi_KF = res.nis_KF/chi2_hi;
            w0 = res.t>=cfg.t0 & res.t<=cfg.t0+2.0;
            w1 = res.t>=cfg.t1 & res.t<=cfg.t1+2.0;
            Y2_AOT_t0 = sum(max(0,phi_IMM(w0)-1))*cfg.dt;
            Y3_AOT_t1 = sum(max(0,phi_IMM(w1)-1))*cfg.dt;

            mask_rms = res.t >= 2.0;
            Y4_RMS_ey = rms(res.ey_true(mask_rms));

            t_to_09_t0 = local_time_to_09(res.mu_log, res.t, cfg.t0, 2); % Damp after t0
            t_to_09_t1 = local_time_to_09(res.mu_log, res.t, cfg.t1, 1); % Dry after t1
            Y5_t09_t0 = t_to_09_t0;  Y5_t09_t1 = t_to_09_t1;

            aot0_kf(r) = sum(max(0,phi_KF(w0)-1))*cfg.dt;
            aot1_kf(r) = sum(max(0,phi_KF(w1)-1))*cfg.dt;

            rawRows = [rawRows; ...
              table(vx, Rc, sR, sRl, sxi, r, Y1_inband, Y2_AOT_t0, Y3_AOT_t1, Y4_RMS_ey, Y5_t09_t0, Y5_t09_t1, ...
                'VariableNames', {'vx','Rcorner','R_scale','Rlqr_scale','sigma_xi','rep', ...
                                  'Y1_inband_pct','Y2_AOT_t0','Y3_AOT_t1','Y4_RMS_ey','Y5_t09_t0','Y5_t09_t1'})];
          end

          [m_AOT0, ci_AOT0]   = bootstrap_mean_ci(rawRows.Y2_AOT_t0);
          [m_AOT1, ci_AOT1]   = bootstrap_mean_ci(rawRows.Y3_AOT_t1);
          [m_t09_0, ci_t09_0] = bootstrap_mean_ci(rawRows.Y5_t09_t0);
          [m_t09_1, ci_t09_1] = bootstrap_mean_ci(rawRows.Y5_t09_t1);

          red_t0 = 100*(1 - mean(rawRows.Y2_AOT_t0)/mean(aot0_kf));
          red_t1 = 100*(1 - mean(rawRows.Y3_AOT_t1)/mean(aot1_kf));

          cell_name = sprintf('cell_vx%g_Rc%g_R%gx_Rlqr%gx_xi%g', vx, Rc, sR, sRl, sxi);
          raw_path  = fullfile(outdir, [cell_name '_raw.csv']);
          writetable(rawRows, raw_path);

          masterRows = [masterRows; ...
            table(cell_id, vx, Rc, sR, sRl, sxi, doe.replications, ...
                  mean(rawRows.Y1_inband_pct), std(rawRows.Y1_inband_pct), ...
                  mean(rawRows.Y2_AOT_t0),   m_AOT0, ci_AOT0(1), ci_AOT0(2), ...
                  mean(rawRows.Y3_AOT_t1),   m_AOT1, ci_AOT1(1), ci_AOT1(2), ...
                  mean(rawRows.Y4_RMS_ey), ...
                  m_t09_0, ci_t09_0(1), ci_t09_0(2), ...
                  m_t09_1, ci_t09_1(1), ci_t09_1(2), ...
                  red_t0, red_t1, ...
                  string(raw_path), ...
            'VariableNames', { ...
              'cell_id','vx','Rcorner','R_scale','Rlqr_scale','sigma_xi','replications', ...
              'Y1_inband_mean','Y1_inband_std', ...
              'Y2_AOT_t0_mean','Y2_AOT_t0_bootMean','Y2_AOT_t0_CI_lo','Y2_AOT_t0_CI_hi', ...
              'Y3_AOT_t1_mean','Y3_AOT_t1_bootMean','Y3_AOT_t1_CI_lo','Y3_AOT_t1_CI_hi', ...
              'Y4_RMS_ey_mean', ...
              'Y5_t09_t0_bootMean','Y5_t09_t0_CI_lo','Y5_t09_t0_CI_hi', ...
              'Y5_t09_t1_bootMean','Y5_t09_t1_CI_lo','Y5_t09_t1_CI_hi', ...
              'AOT_reduction_t0_pct','AOT_reduction_t1_pct', ...
              'raw_csv_path'} )];

        end
      end
    end
  end
end

index_path = fullfile(outdir, 'DOE_master_index.csv');
writetable(masterRows, index_path);
fprintf('\n[Stage 7] DOE complete. Master index: %s\n', index_path);
end

%           STAGE 8 — ANALYSIS (H1/H2/H3 + Sensitivity)
function out = run_stage8_gold(modes, K, cfg)
alpha_hi = ifelse_local(isfield(cfg,'aggressive') && cfg.aggressive, 0.95, 0.975);
chi2_hi  = chi2inv_local(alpha_hi,3);
chi2_lo  = chi2inv_local(0.025,3);
wlen     = ifelse_local(isfield(cfg,'aggressive') && cfg.aggressive, 3.0, 2.0);

% H1
inband_pct = zeros(cfg.S_H1H2,1);
for s = 1:cfg.S_H1H2
    rng(1000+s);
    res = run_trial(modes, cfg.vx, 1/cfg.Rcorner, K, cfg.R, cfg.Qbase, cfg.Qscale_per_mode, ...
                    cfg.Pi, cfg.dt, cfg.T, cfg.t0, cfg.t1, 0.0, 'singleKF');
    steady = (res.t>=2.0 & res.t<=cfg.t0-0.5) | ...
             (res.t>=cfg.t0+wlen & res.t<=cfg.t1-0.5) | ...
             (res.t>=cfg.t1+wlen);
    inband_pct(s) = 100*mean(res.nis_IMM(steady)>=chi2_lo & res.nis_IMM(steady)<=chi2_hi);
end
[mu_pct, ci_pct] = mean_ci(inband_pct);
H1_accept = (mu_pct - ci_pct) >= 95;
h1_margin = (mu_pct - ci_pct) - 95;

% H2
AOT_IMM = zeros(cfg.S_H1H2,2); AOT_KF = AOT_IMM;
DUR_IMM = zeros(cfg.S_H1H2,2); DUR_KF = DUR_IMM;
PEAK_IMM = zeros(cfg.S_H1H2,2); PEAK_KF = PEAK_IMM;
eps_den = 1e-3;

for s = 1:cfg.S_H1H2
    rng(2000+s);
    res = run_trial(modes, cfg.vx, 1/cfg.Rcorner, K, cfg.R, cfg.Qbase, cfg.Qscale_per_mode, ...
                    cfg.Pi, cfg.dt, cfg.T, cfg.t0, cfg.t1, 0.0, 'compareKF');
    phiI = res.nis_IMM/chi2_hi;  phiK = res.nis_KF/chi2_hi;
    win0 = res.t>=cfg.t0 & res.t<=cfg.t0+wlen;
    win1 = res.t>=cfg.t1 & res.t<=cfg.t1+wlen;

    AOT_IMM(s,1) = sum(max(0,phiI(win0)-1))*cfg.dt;
    AOT_KF(s,1)  = sum(max(0,phiK(win0)-1))*cfg.dt;
    AOT_IMM(s,2) = sum(max(0,phiI(win1)-1))*cfg.dt;
    AOT_KF(s,2)  = sum(max(0,phiK(win1)-1))*cfg.dt;

    DUR_IMM(s,1) = sum(phiI(win0)>1)*cfg.dt;      DUR_KF(s,1) = sum(phiK(win0)>1)*cfg.dt;
    DUR_IMM(s,2) = sum(phiI(win1)>1)*cfg.dt;      DUR_KF(s,2) = sum(phiK(win1)>1)*cfg.dt;

    PEAK_IMM(s,1) = max(phiI(win0));              PEAK_KF(s,1) = max(phiK(win0));
    PEAK_IMM(s,2) = max(phiI(win1));              PEAK_KF(s,2) = max(phiK(win1));
end

abs_dAOT0   = AOT_KF(:,1) - AOT_IMM(:,1);
abs_dAOT1   = AOT_KF(:,2) - AOT_IMM(:,2);
pct_red0    = 100*(1 - AOT_IMM(:,1)./max(AOT_KF(:,1),eps_den));
pct_red1    = 100*(1 - AOT_IMM(:,2)./max(AOT_KF(:,2),eps_den));
[m_d0,c_d0] = mean_ci(abs_dAOT0);           [m_pr0,c_pr0] = mean_ci(pct_red0);
[m_d1,c_d1] = mean_ci(abs_dAOT1);           [m_pr1,c_pr1] = mean_ci(pct_red1);

[m_dur0,c_dur0]   = mean_ci(DUR_KF(:,1)-DUR_IMM(:,1));
[m_dur1,c_dur1]   = mean_ci(DUR_KF(:,2)-DUR_IMM(:,2));
[m_peak0,c_peak0] = mean_ci(PEAK_KF(:,1)-PEAK_IMM(:,1));
[m_peak1,c_peak1] = mean_ci(PEAK_KF(:,2)-PEAK_IMM(:,2));

H2_accept0 = (m_d0 - c_d0) > 0;
H2_accept1 = (m_d1 - c_d1) > 0;

% H3
sigma_grid = cfg.sigma_xi_grid(:);  Sx = numel(sigma_grid);
rms_ey_vs_base = zeros(Sx,1);  pex_vs_base = zeros(Sx,1);  rms_delta_base = zeros(Sx,1);
rms_ey_vs_soft = zeros(Sx,1);  pex_vs_soft = zeros(Sx,1);  rms_delta_soft = zeros(Sx,1);

Rsoft = ifelse_local(isfield(cfg,'aggressive') && cfg.aggressive, 3.0*cfg.R_lqr, 2.0*cfg.R_lqr);
K_soft = discreteLQR_fallback(modes(1).Ad, modes(1).Bd, cfg.Q_lqr, Rsoft);

for i = 1:Sx
    sxi = sigma_grid(i);

    % BASE
    rms_e = zeros(cfg.S_H3,1);  pex = zeros(cfg.S_H3,1);  rmd = zeros(cfg.S_H3,1);
    for s = 1:cfg.S_H3
        rng(3000+100*i+s);
        res = run_trial(modes, cfg.vx, 1/cfg.Rcorner, K, cfg.R, cfg.Qbase, cfg.Qscale_per_mode, ...
                        cfg.Pi, cfg.dt, cfg.T, cfg.t0, cfg.t1, sxi, 'singleKF');
        mask = res.t >= 2.0;  ey = res.ey_true(mask);  de = res.delta(mask);
        rms_e(s) = rms(ey);  pex(s) = mean(abs(ey) > cfg.ey_max);  rmd(s) = rms(de);
    end
    rms_ey_vs_base(i) = mean(rms_e);  pex_vs_base(i) = mean(pex);  rms_delta_base(i) = mean(rmd);

    % SOFT
    rms_e = zeros(cfg.S_H3,1);  pex = zeros(cfg.S_H3,1);  rmd = zeros(cfg.S_H3,1);
    for s = 1:cfg.S_H3
        rng(8000+100*i+s);
        res = run_trial(modes, cfg.vx, 1/cfg.Rcorner, K_soft, cfg.R, cfg.Qbase, cfg.Qscale_per_mode, ...
                        cfg.Pi, cfg.dt, cfg.T, cfg.t0, cfg.t1, sxi, 'singleKF');
        mask = res.t >= 2.0;  ey = res.ey_true(mask);  de = res.delta(mask);
        rms_e(s) = rms(ey);  pex(s) = mean(abs(ey) > cfg.ey_max);  rmd(s) = rms(de);
    end
    rms_ey_vs_soft(i) = mean(rms_e);  pex_vs_soft(i) = mean(pex);  rms_delta_soft(i) = mean(rmd);
end

[beta_rms_base, ci_rms_base] = slope_CI(sigma_grid, rms_ey_vs_base);
[beta_rms_soft, ci_rms_soft] = slope_CI(sigma_grid, rms_ey_vs_soft);
[beta_rmd_base, ci_rmd_base] = slope_CI(sigma_grid, rms_delta_base);
[beta_rmd_soft, ci_rmd_soft] = slope_CI(sigma_grid, rms_delta_soft);
[beta_pex_base, ci_pex_base] = slope_CI_transform(sigma_grid, pex_vs_base, 'asin_sqrt');
[beta_pex_soft, ci_pex_soft] = slope_CI_transform(sigma_grid, pex_vs_soft, 'asin_sqrt');

H3_rms_ok = (ci_rms_base(1) > 0) || (ci_rms_soft(1) > 0);
H3_pex_ok = (ci_pex_base(1) > 0) || (ci_pex_soft(1) > 0);

fprintf('\n=== Stage 8 — Results ===\n');
fprintf('H1: NIS in-band (steady): mean=%.2f%% ± %.2f (margin=%.2f) → %s (target 95%%)\n', ...
        mu_pct, ci_pct, h1_margin, tf(H1_accept));

fprintf('H2 (t0): ΔAOT = %.4fs ± %.4f  | %%reduction = %.1f%% ± %.1f  | ΔDur = %.3fs ± %.3f | ΔPeak = %.2f ± %.2f → %s\n', ...
        m_d0, c_d0, m_pr0, c_pr0, m_dur0, c_dur0, m_peak0, c_peak0, tf(H2_accept0));
fprintf('H2 (t1): ΔAOT = %.4fs ± %.4f  | %%reduction = %.1f%% ± %.1f  | ΔDur = %.3fs ± %.3f | ΔPeak = %.2f ± %.2f → %s\n', ...
        m_d1, c_d1, m_pr1, c_pr1, m_dur1, c_dur1, m_peak1, c_peak1, tf(H2_accept1));

fprintf('H3 (base):  slope RMS(e_y)=%.4f CI[%.4f, %.4f];  slope exceed=%.4f CI[%.4f, %.4f]\n', ...
        beta_rms_base, ci_rms_base(1), ci_rms_base(2), beta_pex_base, ci_pex_base(1), ci_pex_base(2));
fprintf('H3 (soft):  slope RMS(e_y)=%.4f CI[%.4f, %.4f];  slope exceed=%.4f CI[%.4f, %.4f]\n', ...
        beta_rms_soft, ci_rms_soft(1), ci_rms_soft(2), beta_pex_soft, ci_pex_soft(1), ci_pex_soft(2));

fprintf('\n--- Sensitivities (summary) ---\n');
for sc = cfg.R_meas_scales
    inb = zeros(cfg.S_H3,1);
    for s = 1:cfg.S_H3
        rng(4000+round(10*sc)+s);
        res = run_trial(modes, cfg.vx, 1/cfg.Rcorner, K, sc*cfg.R, cfg.Qbase, cfg.Qscale_per_mode, ...
                        cfg.Pi, cfg.dt, cfg.T, cfg.t0, cfg.t1, 0.0, 'singleKF');
        steady = (res.t>=2.0 & res.t<=cfg.t0-0.5) | (res.t>=cfg.t0+wlen & res.t<=cfg.t1-0.5) | (res.t>=cfg.t1+wlen);
        inb(s) = 100*mean(res.nis_IMM(steady)>=chi2_lo & res.nis_IMM(steady)<=chi2_hi);
    end
    fprintf('R-scale %.1fx → NIS in-band mean %.2f%%\n', sc, mean(inb));
end

for sc = cfg.Rlqr_scales
    Ksc = discreteLQR_fallback(modes(1).Ad, modes(1).Bd, cfg.Q_lqr, sc*cfg.R_lqr);
    rmsE = zeros(cfg.S_H3,1);  rmsD = rmsE;
    for s = 1:cfg.S_H3
        rng(5000+round(10*sc)+s);
        res = run_trial(modes, cfg.vx, 1/cfg.Rcorner, Ksc, cfg.R, cfg.Qbase, cfg.Qscale_per_mode, ...
                        cfg.Pi, cfg.dt, cfg.T, cfg.t0, cfg.t1, 0.0, 'singleKF');
        mask = res.t >= 2.0;  rmsE(s) = rms(res.ey_true(mask));  rmsD(s) = rms(res.delta(mask));
    end
    fprintf('R_lqr-scale %.1fx → RMS(e_y)=%.3f m, RMS(δ)=%.3f rad\n', sc, mean(rmsE), mean(rmsD));
end

for v = cfg.vx_grid
    MV = [ build_mode(v,cfg.Rcorner,cfg.m,cfg.Iz,cfg.af,cfg.ar,cfg.CfCr_dry ,cfg.CfCr_dry ,cfg.dt), ...
           build_mode(v,cfg.Rcorner,cfg.m,cfg.Iz,cfg.af,cfg.ar,cfg.CfCr_damp,cfg.CfCr_damp,cfg.dt), ...
           build_mode(v,cfg.Rcorner,cfg.m,cfg.Iz,cfg.af,cfg.ar,cfg.CfCr_wet ,cfg.CfCr_wet ,cfg.dt) ];
    KV = discreteLQR_fallback(MV(1).Ad, MV(1).Bd, cfg.Q_lqr, cfg.R_lqr);
    aot = zeros(cfg.S_H3,2);
    for s = 1:cfg.S_H3
        rng(6000+round(10*v)+s);
        res = run_trial(MV, v, 1/cfg.Rcorner, KV, cfg.R, cfg.Qbase, cfg.Qscale_per_mode, ...
                        cfg.Pi, cfg.dt, cfg.T, cfg.t0, cfg.t1, 0.0, 'singleKF');
        phiI = res.nis_IMM/chi2_hi;  phiK = res.nis_KF/chi2_hi;  win0 = res.t>=cfg.t0 & res.t<=cfg.t0+wlen;
        aot(s,1) = sum(max(0,phiK(win0)-1))*cfg.dt;  aot(s,2) = sum(max(0,phiI(win0)-1))*cfg.dt;
    end
    fprintf('v_x=%.0f → AOT KF/IMM (t0) = %.3f / %.3f s\n', v, mean(aot(:,1)), mean(aot(:,2)));
end

fprintf('\n=== hypothesis checklist ===\n');
fprintf('H1: %s | H2[t0]: %s | H2[t1]: %s | H3-RMS: %s | H3-Exceed: %s\n', ...
    tf(H1_accept), tf(H2_accept0), tf(H2_accept1), tf(H3_rms_ok), tf(H3_pex_ok));

out = struct( ...
  'H1_mean',           mu_pct, ...
  'H1_ci',             ci_pct, ...
  'H1_accept',         H1_accept, ...
  'H2_t0_dAOT_mean',   m_d0, ...
  'H2_t0_dAOT_ci',     c_d0, ...
  'H2_t0_pctRed_mean', m_pr0, ...
  'H2_t0_pctRed_ci',   c_pr0, ...
  'H2_t0_dDur_mean',   m_dur0, ...
  'H2_t0_dDur_ci',     c_dur0, ...
  'H2_t0_dPeak_mean',  m_peak0, ...
  'H2_t0_dPeak_ci',    c_peak0, ...
  'H2_accept_t0',      H2_accept0, ...
  'H2_t1_dAOT_mean',   m_d1, ...
  'H2_t1_dAOT_ci',     c_d1, ...
  'H2_t1_pctRed_mean', m_pr1, ...
  'H2_t1_pctRed_ci',   c_pr1, ...
  'H2_t1_dDur_mean',   m_dur1, ...
  'H2_t1_dDur_ci',     c_dur1, ...
  'H2_t1_dPeak_mean',  m_peak1, ...
  'H2_t1_dPeak_ci',    c_peak1, ...
  'H2_accept_t1',      H2_accept1, ...
  'H3_slope_rms_base',   beta_rms_base, ...
  'H3_ci_rms_base',      ci_rms_base, ...
  'H3_slope_rms_soft',   beta_rms_soft, ...
  'H3_ci_rms_soft',      ci_rms_soft, ...
  'H3_slope_delta_base', beta_rmd_base, ...
  'H3_ci_delta_base',    ci_rmd_base, ...
  'H3_slope_delta_soft', beta_rmd_soft, ...
  'H3_ci_delta_soft',    ci_rmd_soft, ...
  'H3_slope_ex_base',    beta_pex_base, ...
  'H3_ci_ex_base',       ci_pex_base, ...
  'H3_slope_ex_soft',    beta_pex_soft, ...
  'H3_ci_ex_soft',       ci_pex_soft, ...
  'H3_ok_rms',           H3_rms_ok, ...
  'H3_ok_exceed',        H3_pex_ok, ...
  'alpha_hi',            alpha_hi, ...
  'wlen',                wlen );
end

%   CORE TRIAL (IMM + optional KF) — 4-state
function res = run_trial(modes, vx, kappa, K, Rmeas, Qbase, Qscale, Pi, dt, T, t0, t1, sigma_xi, modeFlag)
if nargin<15, sigma_xi=0.0; end
if nargin<16, modeFlag='singleKF'; end

N=round(T/dt);
x_true=zeros(4,1);
xj=zeros(4,3); Pj=repmat(1e-3*eye(4),1,1,3); mu=[1;0;0]; epsp=1e-9;
x_hat_KF=zeros(4,1); P_KF=1e-3*eye(4);

ey_true=zeros(N,1); r_true=zeros(N,1); delta_log=zeros(N,1);
ey_hat_IMM=zeros(N,1); r_hat_IMM=zeros(N,1);
ey_hat_KF=zeros(N,1); r_hat_KF=zeros(N,1);
mu_log=zeros(N,3); nis_IMM=zeros(N,1); nis_KF=zeros(N,1);

delta=0; delta_min=-0.5; delta_max=0.5; t=(0:N-1)'*dt;

for k=1:N
    if t(k)<t0, tr=1; elseif t(k)<t1, tr=2; else, tr=1; end
    Qproc = Qscale(tr)*Qbase; LQ=chol(Qproc,'lower'); LR=chol(Rmeas,'lower');

    x_true = modes(tr).Ad*x_true + modes(tr).Bd*delta + modes(tr).Gd*kappa + LQ*randn(4,1);
    z_true = modes(tr).Hd*x_true + modes(tr).Dd*delta;
    z_meas = z_true + LR*randn(3,1);

    mu_pred = Pi'*mu; x0=zeros(4,3); P0=zeros(4,4,3);
    for j=1:3
        c=Pi(:,j).*mu; if sum(c)<epsp, wts=[1;0;0]; else, wts=c/sum(c); end
        xbar = xj*wts; Pbar=zeros(4);
        for i=1:3, dx=xj(:,i)-xbar; Pbar=Pbar+wts(i)*(Pj(:,:,i)+dx*dx'); end
        x0(:,j)=xbar; P0(:,:,j)=Pbar;
    end

    logL=zeros(3,1); x_upd=zeros(4,3); P_upd=zeros(4,4,3); nuj=zeros(3,3); Sj=zeros(3,3,3);
    for j=1:3
        Ad=modes(j).Ad; Bd=modes(j).Bd; Gd=modes(j).Gd; Hd=modes(j).Hd; Dd=modes(j).Dd;
        Qj=Qscale(j)*Qbase;
        x_pred = Ad*x0(:,j) + Bd*delta + Gd*kappa;
        P_pred = Ad*P0(:,:,j)*Ad' + Qj;
        nu = (z_meas - Dd*delta) - Hd*x_pred;
        S  = Hd*P_pred*Hd' + Rmeas;
        Kf = (P_pred*Hd')/S;
        x_upd(:,j) = x_pred + Kf*nu;
        P_upd(:,:,j) = (eye(4)-Kf*Hd)*P_pred;
        logL(j)=log_gaussian_pdf(nu,S); nuj(:,j)=nu; Sj(:,:,j)=S;
    end
    mu = softmax_log(log(mu_pred+epsp)+logL, epsp);
    mu_log(k,:)=mu.';

    x_IMM = x_upd*mu;
    [~,jmax]=max(mu);
    nis_IMM(k) = nuj(:,jmax)' * (Sj(:,:,jmax)\nuj(:,jmax));

    if strcmpi(modeFlag,'compareKF')
        Ad=modes(1).Ad; Bd=modes(1).Bd; Gd=modes(1).Gd; Hd=modes(1).Hd; Dd=modes(1).Dd;
        x_predK = Ad*x_hat_KF + Bd*delta + Gd*kappa;
        P_predK = Ad*P_KF*Ad' + Qbase;
        nuK = (z_meas - Dd*delta) - Hd*x_predK;
        SK  = Hd*P_predK*Hd' + Rmeas;
        KfK = (P_predK*Hd')/SK;
        x_hat_KF = x_predK + KfK*nuK;
        P_KF     = (eye(4)-KfK*Hd)*P_predK;
        r_hat_KF(k)=x_hat_KF(4); ey_hat_KF(k)=x_hat_KF(1);
        nis_KF(k)= nuK' * (SK\nuK);
    end

    xi = sigma_xi * randn(1,1);
    u_c = -K * x_IMM + xi;
    delta = min(max(u_c,delta_min),delta_max);

    ey_true(k)=x_true(1); r_true(k)=x_true(4); delta_log(k)=delta;
    ey_hat_IMM(k)=x_IMM(1); r_hat_IMM(k)=x_IMM(4);
    xj=x_upd; Pj=P_upd;
end

res = struct('t',t,'ey_true',ey_true,'r_true',r_true,'delta',delta_log, ...
             'ey_hat_IMM',ey_hat_IMM,'r_hat_IMM',r_hat_IMM, ...
             'ey_hat_KF',ey_hat_KF,'r_hat_KF',r_hat_KF, ...
             'mu_log',mu_log,'nis_IMM',nis_IMM,'nis_KF',nis_KF);
end

%  STAGE 8 — Model Critique & Iteration
%  Iteration: (1) add slow measurement biases b_ay, b_r to the state
%             (2) make IMM transition matrix stickier
function run_stage9_iteration(modes_base, K, cfg)
% Stickier Pi
Pi_sticky = [0.97 0.03 0.00;
             0.03 0.94 0.03;
             0.00 0.03 0.97];

% Bias-augmented modes (6×6)
tau_bias = [8.0, 12.0];           % [s] for b_ay, b_r
modes_aug = build_bias_augmented_modes(modes_base, cfg.dt, tau_bias);

% Extend Qbase to 6×6
q_bay = (0.03)^2 * cfg.dt;
q_br  = (0.01)^2 * cfg.dt;
Qbase6 = blkdiag(cfg.Qbase, diag([q_bay, q_br]));

% Pre (4-state) vs Post (6-state) single runs for a quick check
res_pre  = run_trial_generic(modes_base, cfg.vx, 1/cfg.Rcorner, K, cfg.R, cfg.Qbase, ...
                             cfg.Qscale_per_mode, cfg.Pi, cfg.dt, cfg.T, cfg.t0, cfg.t1, 0.0, 'compareKF');
res_post = run_trial_generic(modes_aug,  cfg.vx, 1/cfg.Rcorner, K, cfg.R, Qbase6,     ...
                             cfg.Qscale_per_mode, Pi_sticky, cfg.dt, cfg.T, cfg.t0, cfg.t1, 0.0, 'compareKF');

chi2_hi = chi2inv_local(0.975,3);
win0 = res_pre.t >= cfg.t0 & res_pre.t <= cfg.t0+2.0;

phi_pre  = res_pre.nis_IMM  / chi2_hi;
phi_post = res_post.nis_IMM / chi2_hi;

AOT_pre  = sum(max(0,phi_pre(win0)-1))*cfg.dt;
AOT_post = sum(max(0,phi_post(win0)-1))*cfg.dt;
Dur_pre  = sum(phi_pre(win0)>1)*cfg.dt;
Dur_post = sum(phi_post(win0)>1)*cfg.dt;
Pk_pre   = max(phi_pre(win0));
Pk_post  = max(phi_post(win0));

fprintf('Stage 8 check (Dry->Damp, 2 s):  ΔAOT %.4f→%.4f  ΔDur %.3f→%.3f  Peak %.2f→%.2f\n', ...
        AOT_pre, AOT_post, Dur_pre, Dur_post, Pk_pre, Pk_post);

% Plots (post only)
figure('Name','Stage 8 — IMM (bias-augmented) mode posteriors','Color','w');
plot(res_post.t, res_post.mu_log, 'LineWidth', 1.1); grid on; hold on;
yline(0.9,'k:','0.9'); xline(cfg.t0,'k:'); xline(cfg.t1,'k:');
xlabel('time [s]'); ylabel('P(mode)'); legend('Dry','Damp','Wet','Location','best');

figure('Name','Stage 8 — NIS (post)','Color','w');
plot(res_post.t, res_post.nis_IMM, 'b-'); hold on; yline(chi2_hi,'k:','\chi^2_{0.975}');
xline(cfg.t0,'k:'); xline(cfg.t1,'k:'); grid on; ylabel('NIS'); xlabel('time [s]');
end

% Generic trial for 4- or 6-state models (IMM + optional single-KF)
function res = run_trial_generic(modes, vx, kappa, K, Rmeas, Qbase, Qscale, Pi, dt, T, t0, t1, sigma_xi, modeFlag)
if nargin<15, sigma_xi=0.0; end
if nargin<16, modeFlag='singleKF'; end

n = size(modes(1).Ad,1);   % state dimension (4 or 6)
p = size(modes(1).Hd,1);   % measurements (3)
M = numel(modes);

N = round(T/dt);

x_true = zeros(n,1);
xj     = zeros(n,M);
Pj     = repmat(1e-3*eye(n),1,1,M);
mu     = [1; zeros(M-1,1)];
epsp   = 1e-9;

x_hat_KF = zeros(n,1);  P_KF = 1e-3*eye(n);

ey_true    = zeros(N,1);
r_true     = zeros(N,1);
delta_log  = zeros(N,1);
ey_hat_IMM = zeros(N,1);
r_hat_IMM  = zeros(N,1);
ey_hat_KF  = zeros(N,1);
r_hat_KF   = zeros(N,1);
mu_log     = zeros(N,M);
nis_IMM    = zeros(N,1);
nis_KF     = zeros(N,1);

delta     = 0;
delta_min = -0.5;  delta_max = 0.5;
t         = (0:N-1)'*dt;

for k=1:N
    if t(k)<t0, tr=1; elseif t(k)<t1, tr=2; else, tr=1; end

    Qproc = ensure_spd(Qscale(tr)*Qbase, 1e-14);
    LQ    = chol(Qproc,'lower');
    Rspd  = ensure_spd(Rmeas, 1e-14);
    LR    = chol(Rspd,'lower');

    x_true = modes(tr).Ad*x_true + modes(tr).Bd*delta + modes(tr).Gd*kappa + LQ*randn(n,1);
    z_true = modes(tr).Hd*x_true + modes(tr).Dd*delta;
    z_meas = z_true + LR*randn(p,1);

    mu_pred = Pi'*mu; x0=zeros(n,M); P0=zeros(n,n,M);
    for j=1:M
        c=Pi(:,j).*mu; if sum(c)<epsp, wts=[1; zeros(M-1,1)]; else, wts=c/sum(c); end
        xbar = xj*wts; Pbar=zeros(n);
        for i=1:M, dx=xj(:,i)-xbar; Pbar=Pbar+wts(i)*(Pj(:,:,i)+dx*dx'); end
        x0(:,j)=xbar; P0(:,:,j)=Pbar;
    end

    logL=zeros(M,1); x_upd=zeros(n,M); P_upd=zeros(n,n,M); nuj=zeros(p,M); Sj=zeros(p,p,M);
    for j=1:M
        Ad=modes(j).Ad; Bd=modes(j).Bd; Gd=modes(j).Gd; Hd=modes(j).Hd; Dd=modes(j).Dd;
        Qj = ensure_spd(Qscale(j)*Qbase, 1e-14);
        x_pred = Ad*x0(:,j) + Bd*delta + Gd*kappa;
        P_pred = ensure_spd(Ad*P0(:,:,j)*Ad' + Qj, 1e-14);
        nu = (z_meas - Dd*delta) - Hd*x_pred;
        S  = ensure_spd(Hd*P_pred*Hd' + Rspd, 1e-12);
        Kf = (P_pred*Hd')/S;
        x_upd(:,j) = x_pred + Kf*nu;
        P_upd(:,:,j) = ensure_spd((eye(n)-Kf*Hd)*P_pred, 1e-14);
        logL(j)=log_gaussian_pdf(nu,S); nuj(:,j)=nu; Sj(:,:,j)=S;
    end
    mu = softmax_log(log(mu_pred+epsp)+logL, epsp);
    mu_log(k,:)=mu.';

    x_IMM = x_upd*mu;
    [~,jmax]=max(mu);
    nis_IMM(k) = nuj(:,jmax)' * (Sj(:,:,jmax)\nuj(:,jmax));

    if strcmpi(modeFlag,'compareKF')
        Ad=modes(1).Ad; Bd=modes(1).Bd; Gd=modes(1).Gd; Hd=modes(1).Hd; Dd=modes(1).Dd;
        x_predK = Ad*x_hat_KF + Bd*delta + Gd*kappa;
        P_predK = ensure_spd(Ad*P_KF*Ad' + Qbase, 1e-14);
        nuK = (z_meas - Dd*delta) - Hd*x_predK;
        SK  = ensure_spd(Hd*P_predK*Hd' + Rspd, 1e-12);
        KfK = (P_predK*Hd')/SK;
        x_hat_KF = x_predK + KfK*nuK;
        P_KF     = ensure_spd((eye(n)-KfK*Hd)*P_predK, 1e-14);
        r_hat_KF(k)=x_hat_KF(4); ey_hat_KF(k)=x_hat_KF(1);
        nis_KF(k)= nuK' * (SK\nuK);
    end

    % control with driver jitter — handle K(1×4) vs state n×1
    xi = sigma_xi * randn(1,1);
    if size(K,2) ~= n
        if size(K,2)==4 && n>4
            x_for_ctrl = x_IMM(1:4);
        else
            error('K dimension mismatch: K is %dx%d, state is %dx1.', size(K,1), size(K,2), n);
        end
    else
        x_for_ctrl = x_IMM;
    end
    u_c  = -K * x_for_ctrl + xi;
    delta = min(max(u_c,delta_min),delta_max);

    ey_true(k)=x_true(1); r_true(k)=x_true(4); delta_log(k)=delta;
    ey_hat_IMM(k)=x_IMM(1); r_hat_IMM(k)=x_IMM(4);
    xj=x_upd; Pj=P_upd;
end

res = struct('t',t,'ey_true',ey_true,'r_true',r_true,'delta',delta_log, ...
             'ey_hat_IMM',ey_hat_IMM,'r_hat_IMM',r_hat_IMM, ...
             'ey_hat_KF',ey_hat_KF,'r_hat_KF',r_hat_KF, ...
             'mu_log',mu_log,'nis_IMM',nis_IMM,'nis_KF',nis_KF);
end

% Build 6-state bias-augmented modes from 4-state modes
function modes6 = build_bias_augmented_modes(modes4, dt, tau_bias)
if numel(tau_bias) ~= 2
    error('tau_bias must be [tau_bay, tau_br] in seconds.');
end
a_b = 1 - dt./tau_bias(:)';   % discrete AR(1) poles

modes6 = repmat(struct('Ad',[],'Bd',[],'Gd',[],'Hd',[],'Dd',[]), 1, numel(modes4));
for j = 1:numel(modes4)
    Ad4 = modes4(j).Ad;  Bd4 = modes4(j).Bd;  Gd4 = modes4(j).Gd;
    Hd4 = modes4(j).Hd;  Dd  = modes4(j).Dd;

    Ad6 = blkdiag(Ad4, diag(a_b));
    Bd6 = [Bd4; 0; 0];
    Gd6 = [Gd4; 0; 0];

    H6 = [Hd4(1,:)  1 0;     % a_y  + b_ay
          Hd4(2,:)  0 1;     % r    + b_r
          Hd4(3,:)  0 0];    % e_y

    modes6(j).Ad = Ad6; modes6(j).Bd = Bd6; modes6(j).Gd = Gd6;
    modes6(j).Hd = H6;  modes6(j).Dd = Dd;
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% HELPERS
function t_hit = local_time_to_09(mu_log, t, t_start, mode_id)
idx0 = find(t >= t_start, 1, 'first');
idx = idx0 - 1 + find(mu_log(idx0:end, mode_id) >= 0.9, 1, 'first');
if isempty(idx), t_hit = NaN; else, t_hit = t(idx) - t(idx0); end
end

function [m, ci] = bootstrap_mean_ci(x)
x = x(:); n = numel(x);
B = 2000; mbs = zeros(B,1);
for b=1:B, idx = randi(n, n, 1); mbs(b) = mean(x(idx)); end
m  = mean(x);
ci = quantile(mbs, [0.025 0.975]);
end

function [mu,ci] = mean_ci(x)
x=x(:); S=numel(x); mu=mean(x); s=std(x,0,1); ci=1.96*s/sqrt(S);
end

function [slope, ci] = slope_CI(x,y)
x = x(:); y = y(:); n = numel(x);
xm = mean(x); xs = std(x); if xs < 1e-12, slope = 0; ci = [0 0]; return; end
xz = (x - xm) / xs;
slope = (xz'*(y - mean(y))) / (xz'*xz); slope = slope / xs;
B = 2000; bs = zeros(B,1);
for b = 1:B
    ok=false; tries=0;
    while ~ok && tries<10
        idx=randi(n,n,1); xb=x(idx); yb=y(idx);
        if std(xb)>1e-12, ok=true; else, tries=tries+1; end
    end
    if ~ok, xb = x(idx) + 1e-9*randn(n,1); end
    xbm=mean(xb); xbs=std(xb); zb=(xb - xbm) / xbs;
    bs(b)=((zb'*(yb - mean(yb))) / (zb'*zb)) / xbs;
end
ci = quantile(bs,[0.025 0.975]);
end

function ll = log_gaussian_pdf(nu,S)
try
    L = chol(S,'lower');
catch
    S = ensure_spd(S, 1e-12);
    L = chol(S,'lower');
end
y  = L\nu;
ll = -0.5*(y'*y + 2*sum(log(diag(L))) + numel(nu)*log(2*pi));
end

function mu = softmax_log(logw, epsp)
c=max(logw); w=exp(logw-c); w=max(w,epsp); mu=w/sum(w);
end

function x=chi2inv_local(p,k), x=2*gammaincinv(p,k/2); end
function s=tf(ok), if ok, s='ACCEPT'; else, s='REJECT'; end, end

function [slope, ci] = slope_CI_transform(x, y, kind)
x = x(:); y = y(:);
switch lower(kind)
  case 'asin_sqrt'
    y = min(max(y, 1e-6), 1-1e-6);
    z = asin(sqrt(y));
  otherwise
    z = y;
end
[slope, ci] = slope_CI(x, z);
end

function y = ifelse_local(cond,a,b), if cond, y=a; else, y=b; end, end

function Rcal = nis_calibrate_R(modes, K, cfg, R0)
if nargin<4, R0 = cfg.R; end
m_meas = 3;
res = run_trial(modes, cfg.vx, 1/cfg.Rcorner, K, R0, cfg.Qbase, cfg.Qscale_per_mode, ...
                cfg.Pi, cfg.dt, cfg.T, cfg.t0, cfg.t1, 0.0, 'singleKF');
wlen = ifelse_local(isfield(cfg,'aggressive') && cfg.aggressive, 3.0, 2.0);
steady = (res.t>=2.0 & res.t<=cfg.t0-0.5) | (res.t>=cfg.t0+wlen & res.t<=cfg.t1-0.5) | (res.t>=cfg.t1+wlen);
nis_mean = mean(res.nis_IMM(steady)); gamma = max(nis_mean/m_meas, 1e-3);
Rcal = gamma * R0;
fprintf('[R-cal] NIS mean=%.3f (target %d) → scale=%.3f → R updated.\n', nis_mean, m_meas, gamma);
end

function A = ensure_spd(A, epsd)
A = 0.5*(A+A.');
emin = min(real(eig(A)));
if ~isfinite(emin) || emin < epsd
    A = A + (epsd - min(emin,0))*eye(size(A));
end
A = A + epsd*eye(size(A));
end

