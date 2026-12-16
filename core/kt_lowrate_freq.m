function L = kt_lowrate_freq(dvd, fsd, names, cfg, I, P0, gridd, optd)
%KT_LOWRATE_FREQ Component frequencies from the reduced-rate record alone (G0, audit A1-02).
%   L = kt_lowrate_freq(dvd, fsd, names, cfg, I, P0, gridd, optd)
%   Uses only dvd (one frame offset), the declared bands in cfg.decim.low and the target
%   roles in names; never the full-rate spectrum, nu_ref or the reference images.
%   names: 'h<k>' = k-th harmonic of the drive series, 'cardiac' = cardiac line,
%          'line<b>' = cfg.decim.low.extra_harm(b) times the cardiac line.
%   cfg.decim.low (declared before G0 was run, see kt_r2_records):
%     drive_band  physiological range of the drive fundamental (Hz)
%     card_band   physiological range of the cardiac line (Hz), if 'cardiac' is a target
%     excl_band   range of a further line whose harmonics are kept out of searches and noise
%     extra_harm  harmonic order of each 'line<b>' relative to the cardiac line
%     margin      abstention threshold on the objective difference between the two best
%                 alias candidates (noise-normalized units = log Bayes factor), default 3
%   Rule: peak of the global spectrum over the folded band, guard 2 bins (as the legacy
%   cardiac search); every frequency in the band that folds onto the peak is a candidate;
%   the drive candidate minimizes the schedule MAP objective of its harmonic series, the
%   cardiac candidate the single-component objective of its line and derived lines (all
%   candidates fold onto the same bins, so the objectives are comparable).
%   L.nu (1 x C), L.status / L.cands / L.cand_phi (cell), L.margin (1 x C), L.rec (low-rate weights).
%
% Author: Hoang Nhut Huynh

lw = cfg.decim.low;
thr = kt_get(cfg, 'decim.low.margin', 3);
win = cfg.rec.window;
Fd = size(dvd, 2);
df = fsd / Fd;
guard = 2 * df;
g = 0:df/4:fsd/2;
G = abs(kt_spectrum(sum(dvd, 1), fsd, g, win));
inner = g > guard & g < fsd/2 - guard;

excl = [];
if isfield(lw, 'excl_band') && ~isempty(lw.excl_band)
    m = inner & g >= lw.excl_band(1) & g <= lw.excl_band(2);
    fv = peak(g, G, m);
    excl = foldf(fsd, fv * (1:12));
end
names = names(:).';
hs = cellfun(@(s) sscanf(s, 'h%d'), names(startsWith(names, 'h')));
nC = numel(names);
L.nu = nan(1, nC); L.status = repmat({''}, 1, nC); L.cands = repmat({''}, 1, nC); L.margin = inf(1, nC);
L.cand_phi = repmat({''}, 1, nC);   % objective of every candidate, same order as L.cands

% --- drive series
[b0, c0] = search(lw.drive_band, excl);
w1 = kt_noise_floor(dvd, fsd, [reshape(foldf(fsd, c0(:) * hs(:).'), 1, []), excl], win, 4*df);   % erratum G0-E1: row vector
rec1 = recon(w1);
phi = zeros(size(c0)); Ps = cell(size(c0));
for i = 1:numel(c0)
    [Ps{i}, phi(i)] = fit_schedule(c0(i) * hs, rec1);
end
[f0, P, mg, st] = choose(c0, phi, Ps);
isd = startsWith(names, 'h');
L.nu(isd) = f0 * hs; L.margin(isd) = mg; L.status(isd) = {st};
L.cands(isd) = {sprintf('%.4f ', c0)}; L.cand_phi(isd) = {sprintf('%.6g ', phi)};
fprintf('  low-rate drive: peak %.4f Hz at %g fps, candidates [%s] -> %.4f Hz (%s, margin %.1f)\n', ...
    b0, fsd, sprintf('%.3f ', c0), f0, st, mg);

% --- cardiac line and lines derived from it
ic = find(strcmp(names, 'cardiac'));
if ~isempty(ic)
    il = find(startsWith(names, 'line'));
    kh = 1;
    if ~isempty(il), kh = [1, lw.extra_harm(cellfun(@(s) sscanf(s, 'line%d'), names(il)))]; end
    [bc, cc] = search(lw.card_band, [foldf(fsd, f0 * (1:max(hs))), excl]);
    tau = kt_timing_model(I.stim_idx, I.k_idx, fsd, P);
    Yc = kt_spectrum(dvd, fsd, foldf(fsd, cc(1) * kh), win);     % same bins for every candidate
    phc = zeros(size(cc));
    for i = 1:numel(cc)
        Cc = kt_alias_map(cc(i) * kh, fsd, optd.tol);
        for k = 1:numel(kh)
            [~, p] = kt_solve(rec1, Yc(:, k), tau, Cc(k).signed);
            phc(i) = phc(i) + p;
        end
    end
    [fc, ~, mgc, stc] = choose(cc, phc, num2cell(cc));
    L.nu([ic, il]) = fc * kh; L.margin([ic, il]) = mgc; L.status([ic, il]) = {stc};
    L.cands([ic, il]) = {sprintf('%.4f ', cc)}; L.cand_phi([ic, il]) = {sprintf('%.6g ', phc)};
    fprintf('  low-rate cardiac: peak %.4f Hz, candidates [%s] -> %.4f Hz (%s, margin %.1f)\n', ...
        bc, sprintf('%.3f ', cc), fc, stc, mgc);
end
assert(all(isfinite(L.nu)), 'kt_lowrate_freq: no rule for component(s) %s', strjoin(names(~isfinite(L.nu)), ' '));

% --- final noise weights from the chosen components only
L.rec = recon(kt_noise_floor(dvd, fsd, [foldf(fsd, L.nu), excl], win, 4*df));
L.excl = excl;

    function [b, c] = search(band, away)
        m = inner;
        for j = find(m)
            m(j) = ~isempty(candidates(g(j), band, fsd)) && all(abs(g(j) - away) > guard);
        end
        b = peak(g, G, m);
        c = candidates(b, band, fsd);
    end
    function r = recon(w)
        pr = cfg.rec.prior; if strcmp(pr, 'laplace'), pr = 'external'; end
        r = kt_recon_matrix(I.J, w, pr, cfg.rec.alpha, kt_get(cfg, 'rtr_laplace', []));
    end
    function [Pb, p] = fit_schedule(nus, r)
        Ca = kt_alias_map(nus, fsd, optd.tol);
        ok = [Ca.valid] & arrayfun(@(cc) sum([Ca.group] == cc.group) == 1, Ca);
        Y = kt_spectrum(dvd, fsd, [Ca(ok).bin], win);
        [Pb, ti] = kt_estimate_timing_map(Y, [Ca(ok).signed], I.stim_idx, I.k_idx, fsd, P0, gridd, r);
        p = ti.phi_best;
    end
    function [v, Pb, mg, st] = choose(c, p, Pc)
        [ps, k] = sort(p);
        v = c(k(1)); Pb = Pc{k(1)};
        mg = inf; if numel(ps) > 1, mg = ps(2) - ps(1); end
        st = 'ok'; if mg < thr, st = 'abstain'; end
    end
end

function b = peak(g, G, m)
assert(any(m), 'kt_lowrate_freq: empty search band');
gm = g(m); [~, i] = max(G(m)); b = gm(i);
end

function c = candidates(b, band, fs)
% every frequency in band that folds onto b (b in (0, fs/2))
k = 0:ceil(band(2)/fs) + 1;
c = unique([k*fs + b, k*fs - b]);
c = c(c >= band(1) & c <= band(2) & c > 0);
c = c(abs(foldf(fs, c) - b) < 1e-9);
end

function b = foldf(fs, v)
b = abs(mod(v + fs/2, fs) - fs/2);
end
