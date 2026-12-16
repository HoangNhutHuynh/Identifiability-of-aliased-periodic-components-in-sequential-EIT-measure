function out = kt_exp_decim(cfg)
%KT_EXP_DECIM E7: frame-rate reduction on real data, scored against a measured reference.
%   out = kt_exp_decim(cfg)
%   Keeping every D-th frame (D = cfg.decim.factor) lowers the frame rate to
%   fs/D while every measurement keeps its acquisition offset tau inside the
%   frame. Harmonics that are below Nyquist at fs but above it at fs/D become
%   aliased. Their images reconstructed at the full rate (no aliasing; k-t and
%   yerworth coincide there) are the reference, so every method can be scored
%   on real data with rho_ref / amp_ref / relerr_ref, as in the simulations.
%   All D frame offsets are used (D disjoint sub-records); metrics are logged
%   per offset (param 'offset').
%   cfg.decim.timing: 'decimated' re-estimates the schedule (equal slots, MAP)
%   from the low-rate data only; 'full' uses the schedule from the full rate.
%   Components: harmonics of f0 that are unaliased at fs (plus the cardiac line
%   when cfg.real.cardiac_search is set).
%   Options added for the R2 review (all off by default):
%     cfg.decim.timing = 'uniform'  k-t / phase correction use the FTC schedule
%                                   (measurements uniform over the full-rate frame)
%     cfg.decim.alt_refs = true     every baseline is also reconstructed at the full
%                                   rate; logs rho_ref_<method> and rho_self
%     cfg.decim.duty_max = 1        bounds the re-estimated duty by duty_max/D
%     cfg.decim.nuisance_l0 = true  adds an unaliased line at the folded bin of every
%                                   aliased component ('kt' solves the pair jointly)
%   Option added for the R3 review (off by default):
%     cfg.decim.nuisance_select = 'evidence'  adds method 'kt_sel': for every aliased
%                                   component the model with and without the unaliased
%                                   line at its folded bin is chosen by the smaller negative
%                                   log evidence (kt_log_evidence), i.e. without knowing
%                                   which bins collide; logs 'sel_pair' and 'dnle'
%   Options added for the G0 audit (Reviewer 2, 2026-12-08; defaults = legacy behaviour):
%     cfg.decim.freq_source = 'low'  component frequencies, noise weights and alias orders
%                                   from each reduced-rate offset alone (kt_lowrate_freq,
%                                   bands in cfg.decim.low); default 'full' = from the
%                                   full-rate record (oracle frequency, legacy)
%     cfg.decim.ftc = 'stored'|'truetime'  adapted FTC on the stored rows (kt_ftc_rows);
%                                   default 'native' (EIDORS, reciprocity-completed rows)
%     cfg.decim.duty_max (above) is applied inside the schedule fit; the unconstrained fit
%                                   is also logged ('duty_unconstrained_x_factor')
%   Evaluation rows per component and offset: nu_hat, nu_ref, freq_err_rel, within_quarter_fs (|nu_hat - nu_ref| < fs'/4;
%   named alias_ok in the G0/C5 files), alias_order_ref, alias_order_hat, signed_alias_match.
%   out.manifest: inference provenance per offset and component (no reference values).
%   Options added for G0-Close C5 (Reviewer 2, 2026-12-09; defaults = G0 behaviour):
%     cfg.decim.weights = 'full'|'low'   noise weights W of the reconstruction (all methods);
%                                   default 'auto' = low-rate W iff freq_source = 'low' (G0).
%                                   'low' with oracle frequencies: kt_noise_floor of the offset at
%                                   the folded oracle bins, same rule as kt_lowrate_freq (L.rec)
%     cfg.decim.timing_weights          W of the schedule fit; default = decim.weights
%     cfg.decim.sweep = struct('target', name, 'k', bins)  diagnostic: the target frequency is
%                                   moved to nu_ref + k*fs'/F' with schedule, W, prior and the other
%                                   frequencies fixed; the run's own frequency is added; out.sweep
%   Logged as well: lam2 and source of both W, duty bound hit and ties of the schedule grid,
%   SHA-256 of every reference image and of J, element areas, full-rate W and tau (out.refhash).
%
% Author: Hoang Nhut Huynh

run = kt_run_begin(cfg, 'E7decim');
try
    kt_init_eidors(cfg);
    Mdl = kt_build_models(cfg, false);
    I = Mdl.inv;
    fs = cfg.real.fs;
    [v, pairs, info] = kt_read_goe_raw(cfg.real.files, cfg.acq.n_elec);
    mrow = kt_match_rows(I.fmdl, pairs);
    I.J = I.J(mrow, :); I.vh = I.vh(mrow); I.stim_idx = I.stim_idx(mrow); I.k_idx = pairs(:, 3);
    dv = v ./ mean(v, 2) - 1;
    F = size(dv, 2);
    fprintf('%s: %d frames at %g Hz, %d measurements\n', info.format, F, fs, size(dv, 1));

    % --- components unaliased at the full rate
    g = sum(dv, 1);
    fgrid = 0:fs/F/4:fs/2;
    G = abs(kt_spectrum(g, fs, fgrid, cfg.rec.window));
    band = fgrid >= cfg.real.f0_search(1) & fgrid <= cfg.real.f0_search(2);
    fb = fgrid(band); [~, ib] = max(G(band)); f0 = fb(ib);
    nu = f0 * (1:cfg.real.n_harm);
    names = arrayfun(@(h) sprintf('h%d', h), 1:numel(nu), 'UniformOutput', false);
    if ~isempty(cfg.real.cardiac_search)
        bandc = fgrid >= cfg.real.cardiac_search(1) & fgrid <= cfg.real.cardiac_search(2);
        fbh = abs(mod(nu + fs/2, fs) - fs/2);
        for k = 1:numel(fbh), bandc = bandc & abs(fgrid - fbh(k)) > 2*fs/F; end
        fc = fgrid(bandc); [~, ic] = max(G(bandc));
        nu(end+1) = fc(ic); names{end+1} = 'cardiac';
    end
    for b = 1:numel(cfg.real.extra_search)    % extra unaliased lines (e.g. slow respiration)
        fb_h = abs(mod(nu + fs/2, fs) - fs/2);
        bandx = fgrid >= cfg.real.extra_search{b}(1) & fgrid <= cfg.real.extra_search{b}(2);
        for k = 1:numel(fb_h), bandx = bandx & abs(fgrid - fb_h(k)) > 2*fs/F; end
        fx = fgrid(bandx); [~, ix] = max(G(bandx));
        nu(end+1) = fx(ix); names{end+1} = sprintf('line%d', b); %#ok<AGROW>
        fprintf('extra line %d at %.3f Hz\n', b, fx(ix));
    end
    opt = struct('window', cfg.rec.window, 'tol', cfg.rec.tol_factor*fs/F, 'l_max', cfg.rec.l_max);
    C = kt_alias_map(nu, fs, opt.tol);
    keep = [C.valid] & [C.ell] == 0 & arrayfun(@(c) sum([C.group] == c.group) == 1, C);
    nu = nu(keep); names = names(keep); C = C(keep);
    fprintf('f0 = %.3f Hz; reference components (unaliased at %g Hz): %s\n', f0, fs, strjoin(names, ' '));

    % --- reference at the full rate
    w = kt_noise_floor(dv, fs, [[C.bin], cfg.real.extra_excl], cfg.rec.window, 4*fs/F);
    prior = cfg.rec.prior;
    if strcmp(prior, 'laplace'), prior = 'external'; end
    rec = kt_recon_matrix(I.J, w, prior, cfg.rec.alpha, Mdl.RtR_laplace);
    P0 = struct('n_stim', I.n_stim, 'mode', cfg.rec.timing_assumed.mode, 'duty', 1, 'shift', 0, 'dir', 1);
    Yf = kt_spectrum(dv, fs, [C.bin], cfg.rec.window);
    Pf = kt_estimate_timing_map(Yf, [C.signed], I.stim_idx, I.k_idx, fs, P0, cfg.rec.duty_grid, rec);
    tau_f = kt_timing_model(I.stim_idx, I.k_idx, fs, Pf);
    Aref = kt_analyze(dv, fs, nu, tau_f, rec, {'kt'}, opt);
    Xref = Aref.X.kt;
    fprintf('full-rate schedule: duty %.2f shift %d dir %+d\n', Pf.duty, Pf.shift, Pf.dir);
    % C5: identity of the reference (complex images) and of the inputs that define it
    refhash = cell(numel(nu) + 4, 4);
    for c = 1:numel(nu), refhash(c, :) = {names{c}, nu(c), kt_hash(Xref(:, c)), norm(Xref(:, c))}; end
    refhash(end-3:end, :) = {'_J', NaN, kt_hash(I.J), norm(I.J, 'fro'); '_area', NaN, kt_hash(I.area), sum(I.area); ...
                             '_w_full', NaN, kt_hash(rec.w), sum(rec.w); '_tau_full', NaN, kt_hash(tau_f), sum(tau_f)};

    % --- alternative full-rate references (R2 review): every baseline also at the full
    %     rate, so each method can be scored against its own full-rate image ('rho_self')
    %     and against the full-rate image of every other method ('rho_ref_<method>')
    alt_refs = kt_get(cfg, 'decim.alt_refs', false);
    Xalt = struct();
    if alt_refs
        Af = kt_analyze(dv, fs, nu, tau_f, rec, {'naive', 'yerworth'}, opt);
        Xalt.naive = Af.X.naive; Xalt.yerworth = Af.X.yerworth; Xalt.kt = Xref;
        if cfg.rec.try_eidors_ftc
            Xff = kt_try_ftc(dv, fs, nu, tau_f, rec, opt, kt_fill_reciprocal(dv, pairs, Mdl.inv.fmdl), mrow, ...
                             kt_get(cfg, 'rec.ftc_method', 'FFT'));
            if ~isempty(Xff), Xalt.ftc = Xff; end
        end
        if any(strcmp(cfg.rec.eidors_temporal, 'time_prior'))
            Xalt.time_prior = kt_time_prior(rec, dv, fs, [C.bin], cfg.rec.window, 2, 0.8);
        end
        fprintf('alternative full-rate references: %s\n', strjoin(fieldnames(Xalt).', ' '));
    end
    self_of = struct('naive', 'naive', 'yerworth', 'yerworth', 'kt_single', 'kt', 'kt', 'kt', ...
                     'kt_auto', 'kt', 'ftc', 'ftc', 'time_prior', 'time_prior');

    % --- reduced frame rate
    D = cfg.decim.factor;
    fsd = fs / D;
    nud = nu * (1 + kt_get(cfg, 'decim.f0_err', 0));   % frequencies used at the reduced rate (sensitivity to f0 error)
    if nud(1) ~= nu(1), fprintf('reduced-rate reconstruction with f0 error %+.2f %%\n', 100*kt_get(cfg, 'decim.f0_err', 0)); end
    rows = {'', NaN, 'timing', 'full_rate', 'duty', Pf.duty; '', NaN, 'signal', 'global', 'f0', f0};
    methods = cfg.rec.methods;
    fsrc = kt_get(cfg, 'decim.freq_source', 'full');
    ftcm = kt_get(cfg, 'decim.ftc', 'native');
    gridd = cfg.rec.duty_grid(cfg.rec.duty_grid <= kt_get(cfg, 'decim.duty_max', inf)/D + 1e-9);   % physical bound inside the fit
    cfg.rtr_laplace = Mdl.RtR_laplace;
    wsrc = kt_get(cfg, 'decim.weights', 'auto');          % C5: W of the reconstruction
    twsrc = kt_get(cfg, 'decim.timing_weights', wsrc);    % C5: W of the schedule fit
    sw = kt_get(cfg, 'decim.sweep', []);
    sweep = zeros(0, 22);
    manifest = cell(0, 19);
    Cd = kt_alias_map(nud, fsd, cfg.rec.tol_factor*fsd/floor(F/D));
    for c = 1:numel(C)
        fprintf('  %-8s %6.2f Hz -> bin %5.2f Hz at %g Hz (ell %d)%s\n', names{c}, nu(c), Cd(c).bin, fsd, Cd(c).ell, ...
            ifelse(Cd(c).valid, '', '  [DC/Nyquist: skipped]'));
        rows = [rows; {'', NaN, names{c}, 'map', 'ell_decimated', Cd(c).ell}]; %#ok<AGROW>
    end
    for o = 0:D-1
        dvd = dv(:, 1+o:D:end);
        Fd = size(dvd, 2);
        optd = opt; optd.tol = cfg.rec.tol_factor*fsd/Fd;
        recd = rec; nudo = nud;
        Lw = struct('status', {repmat({'full_rate_oracle'}, 1, numel(nud))}, ...
                    'cands', {repmat({''}, 1, numel(nud))}, 'cand_phi', {repmat({''}, 1, numel(nud))}, ...
                    'margin', nan(1, numel(nud)));
        if strcmp(fsrc, 'low')           % G0: nothing from the full-rate record enters inference
            Lw = kt_lowrate_freq(dvd, fsd, names, cfg, I, P0, gridd, optd);
            nudo = Lw.nu; recd = Lw.rec;
        elseif ~strcmp(fsrc, 'full')
            error('kt_exp_decim: unknown decim.freq_source "%s"', fsrc);
        end
        recL = [];                       % C5: low-rate noise weights
        if any(strcmp({wsrc, twsrc}, 'low'))
            if strcmp(fsrc, 'low')
                recL = Lw.rec;
            else                         % oracle frequencies: same rule as L.rec in kt_lowrate_freq
                Lx = kt_lowrate_freq(dvd, fsd, names, cfg, I, P0, gridd, optd);   % only Lx.excl is used
                recL = kt_recon_matrix(I.J, kt_noise_floor(dvd, fsd, [abs(mod(nudo + fsd/2, fsd) - fsd/2), Lx.excl], ...
                                       cfg.rec.window, 4*fsd/Fd), prior, cfg.rec.alpha, Mdl.RtR_laplace);
            end
        end
        rect = pickw(twsrc, recd, rec, recL);    % recd is the G0 ('auto') choice at this point
        recd = pickw(wsrc, recd, rec, recL);
        rows = [rows; {'offset', o, 'weights', 'recon', 'is_low_rate', double(~isequal(recd.w, rec.w)); ...
                       'offset', o, 'weights', 'recon', 'lam2', recd.lam2; ...
                       'offset', o, 'weights', 'timing', 'is_low_rate', double(~isequal(rect.w, rec.w)); ...
                       'offset', o, 'weights', 'timing', 'lam2', rect.lam2}]; %#ok<AGROW>
        % C5 addendum (R-C5-01): NOSER is rebuilt from the weighted Hessian, P(W) = diag(J'WJ),
        % so P(cW) = cP(W); the aggregate ratio q_W = lam2 tr(P)/tr(H) is alpha by construction.
        % Per-direction effect of W on the operator: change of R and of diag(P) against full-rate W.
        for wr = {'recon', recd; 'timing', rect}'
            rw = wr{2};
            rows = [rows; {'offset', o, 'weights', wr{1}, 'tr_H', trace(rw.H); ...
                           'offset', o, 'weights', wr{1}, 'tr_lam2P', rw.lam2*trace(rw.RtR); ...
                           'offset', o, 'weights', wr{1}, 'q_W', rw.lam2*trace(rw.RtR)/trace(rw.H); ...
                           'offset', o, 'weights', wr{1}, 'R_reldiff_vs_full', norm(rw.R - rec.R, 'fro')/norm(rec.R, 'fro'); ...
                           'offset', o, 'weights', wr{1}, 'diagP_corr_vs_full', min(min(corrcoef(diag(rw.RtR), diag(rec.RtR))))}]; %#ok<AGROW>
        end
        refhash = [refhash; {sprintf('o%d_w_recon', o), NaN, kt_hash(recd.w), sum(recd.w); ...
                             sprintf('o%d_w_timing', o), NaN, kt_hash(rect.w), sum(rect.w); ...
                             sprintf('o%d_diagP_recon', o), NaN, kt_hash(diag(recd.RtR)), sum(diag(recd.RtR))}]; %#ok<AGROW>
        Cdo = kt_alias_map(nudo, fsd, optd.tol);
        okd = [Cdo.valid] & arrayfun(@(c) sum([Cdo.group] == c.group) == 1, Cdo);
        switch cfg.decim.timing
            case 'full'
                tau_d = tau_f;
            case 'uniform'      % R2 ablation: schedule assumed by FTC (measurements spread uniformly over the full-rate frame)
                Pu = struct('n_stim', I.n_stim, 'mode', 'per_meas', 'duty', 1/D, 'shift', 0, 'dir', 1);
                tau_d = kt_timing_model(I.stim_idx, I.k_idx, fsd, Pu);
            case 'decimated'
                Yd = kt_spectrum(dvd, fsd, [Cdo(okd).bin], cfg.rec.window);
                [Pd, ti] = kt_estimate_timing_map(Yd, [Cdo(okd).signed], I.stim_idx, I.k_idx, fsd, P0, gridd, rect);
                Pu = Pd;
                if numel(gridd) < numel(cfg.rec.duty_grid)   % log what the unconstrained fit would give
                    Pu = kt_estimate_timing_map(Yd, [Cdo(okd).signed], I.stim_idx, I.k_idx, fsd, P0, cfg.rec.duty_grid, rect);
                end
                rows = [rows; {'offset', o, 'timing', 'decimated', 'duty_unconstrained_x_factor', Pu.duty*D}]; %#ok<AGROW>
                % C5 (R-C4-03): grid diagnostics; ties are resolved by the first minimum (dir +1, low shift, low duty)
                rows = [rows; {'offset', o, 'timing', 'decimated', 'grid_duty_max_x_factor', max(gridd)*D; ...
                               'offset', o, 'timing', 'decimated', 'duty_at_bound', double(Pd.duty >= max(gridd) - 1e-12); ...
                               'offset', o, 'timing', 'decimated', 'n_ties', ...
                               nnz(abs(ti.phi(:) - ti.phi_best) <= 1e-9*max(1, abs(ti.phi_best)))}]; %#ok<AGROW>
                tau_d = kt_timing_model(I.stim_idx, I.k_idx, fsd, Pd);
                fprintf('offset %d: schedule at %g Hz: duty %.2f (expected %.2f) shift %d dir %+d\n', ...
                    o, fsd, Pd.duty, Pf.duty/D, Pd.shift, Pd.dir);
                rows = [rows; {'offset', o, 'timing', 'decimated', 'duty_x_factor', Pd.duty*D}]; %#ok<AGROW>
            otherwise
                error('kt_exp_decim: unknown decim.timing "%s"', cfg.decim.timing);
        end
        % R2: optional unaliased nuisance line (ell = 0) at the folded bin of every aliased
        % component, solved jointly by 'kt' (a real-data collision with a measured reference)
        nud_an = nudo;
        if kt_get(cfg, 'decim.nuisance_l0', false)
            ia = find([Cdo.valid] & [Cdo.ell] ~= 0);
            nud_an = [nudo, [Cdo(ia).bin]];
        end
        Ad = kt_analyze(dvd, fsd, nud_an, tau_d, recd, methods, optd);
        mlist = methods;
        if ~isempty(sw)                  % C5 diagnostic sweep of one target frequency
            ct = find(strcmp(names, sw.target));
            sweep = [sweep; sweep_target(dvd, fsd, nudo, ct, nu(ct), tau_d, recd, optd, Xref, I.area, Fd, o, sw.k)]; %#ok<AGROW>
        end
        if strcmp(kt_get(cfg, 'decim.nuisance_select', ''), 'evidence') && isfield(Ad.X, 'kt')
            % R3: blind choice between the k-t model and the k-t model with an unaliased line
            % at the folded bin, by the negative log evidence of each bin
            ia = find([Cdo.valid] & [Cdo.ell] ~= 0);
            An = kt_analyze(dvd, fsd, [nudo, [Cdo(ia).bin]], tau_d, recd, {'kt'}, optd);
            try                     % noise weights of the reduced record
                wd = kt_noise_floor(dvd, fsd, [[Cdo([Cdo.valid]).bin], cfg.real.extra_excl], cfg.rec.window, 4*fsd/Fd);
            catch
                wd = rec.w * Fd / F;    % white-noise scaling of the full-rate weights
            end
            Xs = Ad.X.kt;
            for c = ia
                gA = find([Ad.C.group] == Ad.C(c).group & [Ad.C.valid]);
                gN = find([An.C.group] == An.C(c).group & [An.C.valid]);
                nleA = kt_log_evidence(recd, Ad.Y(:, c), tau_d, [Ad.C(gA).signed], wd);
                nleN = kt_log_evidence(recd, An.Y(:, c), tau_d, [An.C(gN).signed], wd);
                pick = nleN < nleA - kt_get(cfg, 'decim.select_margin', 0);
                if pick, Xs(:, c) = An.X.kt(:, c); end
                rows = [rows; {'offset', o, names{c}, 'kt_sel', 'sel_pair', double(pick); ...
                               'offset', o, names{c}, 'kt_sel', 'dnle', nleA - nleN}]; %#ok<AGROW>
            end
            Ad.X.kt_sel = Xs;
            mlist = [mlist, {'kt_sel'}];
        end
        if cfg.rec.try_eidors_ftc
            switch ftcm
                case 'native'
                    Xf = kt_try_ftc(dvd, fsd, nudo, tau_d, recd, optd, kt_fill_reciprocal(dvd, pairs, Mdl.inv.fmdl), mrow, kt_get(cfg, 'rec.ftc_method', 'FFT'));
                case 'stored'
                    Xf = kt_ftc_rows(dvd, fsd, nudo, recd, optd, pairs, I.n_stim, 1);
                case 'truetime'
                    Xf = kt_ftc_rows(dvd, fsd, nudo, recd, optd, pairs, I.n_stim, 1/D);
                otherwise
                    error('kt_exp_decim: unknown decim.ftc "%s"', ftcm);
            end
            if ~isempty(Xf), Ad.X.ftc = Xf; mlist = [mlist, {'ftc'}]; end %#ok<AGROW>
        end
        for k = 1:numel(cfg.rec.eidors_temporal)
            mt = cfg.rec.eidors_temporal{k};
            if strcmp(mt, 'time_prior')
                Xt = kt_time_prior(recd, dvd, fsd, [Cdo.bin], cfg.rec.window, 2, 0.8);
            else
                Xt = kt_eidors_temporal(Mdl.imdl, Mdl.inv, mrow, dvd, fsd, [Cdo.bin], cfg.rec.window, mt, cfg.rec.alpha);
            end
            if ~isempty(Xt), Ad.X.(mt) = Xt; mlist = [mlist, {mt}]; end %#ok<AGROW>
        end
        if o == 0, A0 = Ad; m0 = mlist; end
        Pm = struct('duty', NaN, 'shift', NaN, 'dir', NaN);
        if exist('Pd', 'var') && strcmp(cfg.decim.timing, 'decimated'), Pm = Pd; end
        for c = 1:numel(C)
            % G0 evaluation: frequency used against the full-rate value (evaluation side only)
            rows = [rows; {'offset', o, names{c}, 'freq', 'nu_hat', nudo(c); 'offset', o, names{c}, 'freq', 'nu_ref', nu(c); ...
                           'offset', o, names{c}, 'freq', 'freq_err_rel', (nudo(c) - nu(c))/nu(c); ...
                           'offset', o, names{c}, 'freq', 'within_quarter_fs', double(abs(nudo(c) - nu(c)) < fsd/4); ...   % was 'alias_ok' in G0/C5: a distance check, not the signed alias order
                           'offset', o, names{c}, 'freq', 'alias_order_ref', Cd(c).ell; 'offset', o, names{c}, 'freq', 'alias_order_hat', Cdo(c).ell; ...
                           'offset', o, names{c}, 'freq', 'signed_alias_match', double(Cdo(c).ell == Cd(c).ell); ...
                           'offset', o, names{c}, 'freq', 'abstain', double(strcmp(Lw.status{c}, 'abstain'))}]; %#ok<AGROW>
            manifest = [manifest; {o, names{c}, fsrc, nudo(c), Cdo(c).bin, Cdo(c).signed, Cdo(c).ell, Lw.status{c}, ...
                strtrim(Lw.cands{c}), Lw.margin(c), Pm.duty*D, cfg.decim.timing, Pm.shift, Pm.dir, ...
                wlabel(recd, rect, rec), size(dvd, 1), ftcm, Fd, strtrim(Lw.cand_phi{c})}]; %#ok<AGROW>
            if ~Cdo(c).valid, continue; end
            for k = 1:numel(mlist)
                m = mlist{k};
                s = kt_compare(Ad.X.(m)(:, c), Xref(:, c), I.area);
                rows = [rows; {'offset', o, names{c}, m, 'rho_ref', s.rho; 'offset', o, names{c}, m, 'amp_ref', s.amp; ...
                               'offset', o, names{c}, m, 'relerr_ref', s.relerr}]; %#ok<AGROW>
                if alt_refs
                    fr = fieldnames(Xalt);
                    for r = 1:numel(fr)
                        s2 = kt_compare(Ad.X.(m)(:, c), Xalt.(fr{r})(:, c), I.area);
                        rows = [rows; {'offset', o, names{c}, m, ['rho_ref_' fr{r}], s2.rho}]; %#ok<AGROW>
                    end
                    if isfield(self_of, m) && isfield(Xalt, self_of.(m))
                        s2 = kt_compare(Ad.X.(m)(:, c), Xalt.(self_of.(m))(:, c), I.area);
                        rows = [rows; {'offset', o, names{c}, m, 'rho_self', s2.rho; ...
                                       'offset', o, names{c}, m, 'relerr_self', s2.relerr}]; %#ok<AGROW>
                    end
                end
            end
            if isfield(Ad.nu_used, 'kt_auto')
                rows = [rows; {'offset', o, names{c}, 'kt_auto', 'kt_auto_ok', ...
                    double(abs(Ad.nu_used.kt_auto(c) - Cdo(c).signed) < 1e-6)}]; %#ok<AGROW>
            end
        end
    end

    % --- summary: aliased components, mean over offsets
    al = find([Cd.ell] ~= 0 & [Cd.valid]);

    % --- figures: reference (full rate) vs every method at the reduced rate (offset 0)
    order = {'naive', 'yerworth', 'ftc', 'time_prior', 'kt'};
    label = {'Naive', 'Phase corr.', 'FTC', 'Temporal prior', 'k-t (proposed)'};
    keepm = ismember(order, m0);
    show = order(keepm); lab_m = label(keepm);
    if ~isempty(al)
        imgs = [{Xref(:, al)}, cellfun(@(k) A0.X.(k)(:, al), show, 'UniformOutput', false)];
        lab = arrayfun(@(c) sprintf('%s %.1f Hz', names{c}, nu(c)), al, 'UniformOutput', false);
        cols = [{sprintf('Reference (%g fps)', fs)}, lab_m];
        fh = kt_plot_grid(I, imgs, cols, lab, false(1, numel(show) + 1), sprintf('E7 %g -> %g fps', fs, fsd), 1, ...
                          struct('mode', 'aligned'));
        kt_save_fig(run, fh, 'fig_decim_aligned');
        fh = kt_plot_grid(I, imgs, cols, lab, false(1, numel(show) + 1), sprintf('E7 %g -> %g fps', fs, fsd), 1, ...
                          struct('mode', 'abs'));
        kt_save_fig(run, fh, 'fig_decim_abs');
        fh = kt_plot_grid(I, imgs, cols, lab, false(1, numel(show) + 1), sprintf('E7 %g -> %g fps', fs, fsd), 1, ...
                          struct('mode', 'error'));
        kt_save_fig(run, fh, 'fig_decim_error');
        sel = find(ismember(names(al), cfg.decim.fig_rows));
        if ~isempty(sel)                 % main-text figure: selected rows only
            imgs_s = cellfun(@(x) x(:, sel), imgs, 'UniformOutput', false);
            fh = kt_plot_grid(I, imgs_s, cols, lab(sel), false(1, numel(show) + 1), sprintf('E7 %g -> %g fps', fs, fsd), 1, ...
                              struct('mode', 'aligned'));
            kt_save_fig(run, fh, 'fig_decim_main');
            fh = kt_plot_grid(I, imgs_s, cols, lab(sel), false(1, numel(show) + 1), sprintf('E7 %g -> %g fps', fs, fsd), 1, ...
                              struct('mode', 'error'));
            kt_save_fig(run, fh, 'fig_decim_error_main');
        end
    end
    parts = {};
    for c = al
        for m = {'yerworth', 'kt'}
            sel = strcmp(rows(:, 3), names{c}) & strcmp(rows(:, 4), m{1}) & strcmp(rows(:, 5), 'rho_ref');
            parts{end+1} = sprintf('%s %s %.3f', names{c}, m{1}, mean(cell2mat(rows(sel, 6)))); %#ok<AGROW>
        end
    end
    summary = sprintf('fs %g -> %g Hz, timing %s | rho_ref (aliased): %s', fs, fsd, cfg.decim.timing, strjoin(parts, '; '));
    out.rows = rows;
    out.refhash = refhash;
    out.sweep = sweep;
    out.sweep_cols = {'offset', 'k_bin', 'nu', 'is_run_freq', 'method', 'rho', 'amp', 'relerr', 'relerr_noconj', ...
        'rho_noconj', 'rho_conj', 'phase_rad', 'disc_complex', 'rho_vs_k0', 'amp_vs_k0', 'rss_data', 'rss_kt_fixed', ...
        'rss_kt_scaled', 'rtd_target_fixed_w', 'rtd_target_scaled_w', 'rtd_target_fixed_u', 'rtd_target_scaled_u'};
    out.manifest = manifest;
    out.manifest_cols = {'offset', 'target', 'f_source', 'nu_hat', 'beta', 'signed', 'alias_order', 'status', ...
        'candidates', 'margin', 'duty_x_D', 'schedule_source', 'shift', 'dir', 'weights_source', 'M_used', 'ftc_mode', 'Fd', ...
        'candidate_objectives'};
    if cfg.save_mat, save(fullfile(run.dir, 'results.mat'), 'out', 'Xref', '-v7'); end
    kt_run_end(run, rows, summary);
catch err
    kt_run_end(run, {}, '', ['FAILED: ' err.message]);
    rethrow(err);
end
end

function s = ifelse(c, a, b)
if c, s = a; else, s = b; end
end

function r = pickw(s, rAuto, rFull, rLow)
% C5: noise-weight source; 'auto' keeps the G0 choice
switch s
    case 'auto', r = rAuto;
    case 'full', r = rFull;
    case 'low',  r = rLow;
    otherwise, error('kt_exp_decim: unknown weight source "%s"', s);
end
end

function s = wlabel(rr, rt, rf)
% weights_source column: G0 labels when reconstruction and schedule use the same W
lab = @(r) ifelse(isequal(r.w, rf.w), 'full_rate', 'reduced_rate');
s = lab(rr);
if ~strcmp(lab(rr), lab(rt)), s = sprintf('recon_%s;timing_%s', lab(rr), lab(rt)); end
end

function T = sweep_target(dvd, fsd, nus0, ct, nuref, tau, rec, opt, Xref, area, Fd, o, ks)
% C5 diagnostic: target moved to nuref + k*fsd/Fd; schedule, W, prior and the other frequencies fixed.
% Rows per frequency: method 1 = naive, 2 = kt. Columns as out.sweep_cols:
%   relerr      min over global phase and conjugation (kt_compare); relerr_noconj: phase only
%   phase_rad   angle of the winning inner product; NaN when amp < 1e-6
%   disc_complex ||xh - x|| / ||x||, no alignment
%   rho/amp_vs_k0  against the same method's image at k = 0 (direction vs scalar change)
%   rss_*       relative weighted RSS of all components (kt_td_residual, squared ratio)
%   rtd_target_* target residual r_TD (norm ratio): nuisance = fixed kt prediction of the other
%               components at the run's own frequencies, same samples and denominator at every k;
%               _w with the panel's W, _u unweighted (comparable across panels)
% The residual columns come from the kt model and are repeated on the naive row.
df = fsd / Fd;
kg = (nus0(ct) - nuref) / df;                 % frequency of this run (G0 estimate or oracle)
kk = unique([ks(:); kg]);
meth = {'naive', 'kt'};
A0 = kt_analyze(dvd, fsd, nus0, tau, rec, {'kt'}, opt);   % nuisance images, fixed for the sweep
ok = [A0.C.valid];
assert(ok(ct), 'sweep_target: target not valid at the run frequency');
it = nnz(ok(1:ct));                           % target position among the valid components
T = nan(2*numel(kk), 22); Xs = cell(2*numel(kk), 1);
a = area(:); x = Xref(:, ct); n2 = sqrt(sum(a .* abs(x).^2));
r = 0;
for i = 1:numel(kk)
    nus = nus0; nus(ct) = nuref + kk(i)*df;
    A = kt_analyze(dvd, fsd, nus, tau, rec, meth, opt);
    assert(isequal([A.C.valid], ok), 'sweep_target: valid set changed along the sweep');
    Xu = A0.X.kt(:, ok); Xu(:, it) = A.X.kt(:, ct);
    q = kt_td_residual(dvd, fsd, [A.C(ok).signed], tau, rec.J, Xu, rec.w, it);
    for j = 1:2
        xh = A.X.(meth{j})(:, ct);
        s = kt_compare(xh, x, area);
        n1 = sqrt(sum(a .* abs(xh).^2));
        ipn = sum(a .* conj(xh) .* x); ipc = sum(a .* xh .* x);
        ph = angle(ipn); if abs(ipc) > abs(ipn), ph = angle(ipc); end
        if s.amp < 1e-6, ph = NaN; end
        r = r + 1;
        T(r, :) = [o, kk(i), nus(ct), double(abs(kk(i) - kg) < 1e-9), j, s.rho, s.amp, s.relerr, ...
                   sqrt(max(n1^2 + n2^2 - 2*abs(ipn), 0))/n2, abs(ipn)/(n1*n2), abs(ipc)/(n1*n2), ph, ...
                   sqrt(sum(a .* abs(xh - x).^2))/n2, NaN, NaN, q.data, q.fixed, q.scaled, ...
                   q.target_fixed_w, q.target_scaled_w, q.target_fixed_u, q.target_scaled_u];
        Xs{r} = xh;
    end
end
for j = 1:2                                   % direction vs scale: against the image at k = 0 (nu_ref)
    i0 = find(T(:, 5) == j & abs(T(:, 2)) < 1e-12, 1);
    for i = find(T(:, 5) == j)'
        s = kt_compare(Xs{i}, Xs{i0}, area);
        T(i, 14:15) = [s.rho, s.amp];
    end
end
end
