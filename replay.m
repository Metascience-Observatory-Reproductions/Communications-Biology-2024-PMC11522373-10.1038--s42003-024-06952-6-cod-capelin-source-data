% Regenerate the 20 value columns (B:U) of three sheets of 42003_2024_6952_MOESM6_ESM.xlsx
% (Supplementary Data 4) of Pednekar et al. (2024), Communications Biology 7, 1386, and compare
% every cell with the published value. Runs in MATLAB and in GNU Octave.
%
% In MATLAB the draws are:
%   rng(0);
%   z_Fig5d    = randn(20,1);   % draws  1-20
%   z_survived = randn(20,1);   % draws 21-40
%   z_consumpt = randn(20,1);   % draws 41-60
% and every row of a sheet is  a(t) + b(t)*z  with two numbers a, b per row (fitted here by least
% squares). Octave's randn uses a different transform from MATLAB's, so under Octave the draws are
% read from matlab_randn_seed0.csv (exported from MATLAB R2026b).

e = dlmread('matlab_randn_seed0.csv', ',', 1, 0);
if exist('OCTAVE_VERSION', 'builtin')
  z = e(1:60, 2);
  src = 'Octave: randn draws read from matlab_randn_seed0.csv';
else
  rng(0);
  z = randn(60, 1);
  fprintf('MATLAB randn equals matlab_randn_seed0.csv draws 1-60: %d\n', isequal(z, e(1:60, 2)));
  src = 'MATLAB: rng(0); randn';
end

sheets = {'Fig5c_consumptionrate', 'Fig5c_survivedpercentage', 'Fig5d'};
pos    = [41, 21, 1];                  % first draw of each sheet (1-based)
total = 0; n_all = 0;
for s = 1:3
  d = dlmread([sheets{s} '.csv'], ',', 1, 0);
  V = d(:, 3:22);                      % rows x 20 (columns B:U)
  zb = z(pos(s):pos(s) + 19);
  A = [ones(20, 1) zb];
  P = A \ V';                          % 2 x rows
  R = V' - A * P;
  const = (max(V, [], 2) - min(V, [], 2)) < 1e-9;
  good = abs(R) <= 1e-9;
  nrow = nnz(~const);
  nok = nnz(all(good, 1)' & ~const);
  fprintf('%s: %d of %d varying rows reproduced (max |published - generated| = %.1e; %d constant rows not counted)\n', ...
          sheets{s}, nok, nrow, max(max(abs(R(:, ~const)))), nnz(const));
  total = total + nnz(good(:, ~const)); n_all = n_all + 20 * nrow;
end
fprintf('(%s)\n', src);
fprintf('\n%d of %d published cells (3 sheets x 20 columns, rows with b ~= 0) reproduced as a + b*z with MATLAB rng(0) randn draws 1-60.\n', total, n_all);
if total ~= n_all
  exit(1);
end
