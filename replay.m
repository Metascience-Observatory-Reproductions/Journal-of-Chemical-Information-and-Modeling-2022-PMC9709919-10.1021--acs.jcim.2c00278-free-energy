% Regenerate the two standard-deviation columns of Supporting Information Tables S4-S12 of
% Liu et al. 2022, J. Chem. Inf. Model. 62, 5645-5665 (doi:10.1021/acs.jcim.2c00278), and compare
% them with moe_mt_tables_S4_S12.csv. Runs in MATLAB and in GNU Octave.
%
% MATLAB's start-up generator (a fresh session, or rng('default')) is the Mersenne Twister seeded
% with 5489. Octave has no such default, so the same state is loaded from
% mt19937_seed5489_state.txt (624 state words plus the position word).

if exist('OCTAVE_VERSION', 'builtin')
  rand('state', load('mt19937_seed5489_state.txt'));
else
  rng('default');
end

fid = fopen('moe_mt_tables_S4_S12.csv', 'r', 'n', 'UTF-8');
fgetl(fid);                                           % header
C = textscan(fid, repmat('%s', 1, 11), 'Delimiter', ',');
fclose(fid);
tab = C{1}; lig = C{4}; pub_amber = C{8}; pub_garf = C{9};

tables = {'S4', 'S5', 'S6', 'S7', 'S8', 'S9', 'S10', 'S11', 'S12'};
skipped = rand(9233, 1);                              % draws 0-9232: not in these tables
claimed = 0; reproduced = 0;
for t = 1:numel(tables)
  rows = find(strcmp(tab, tables{t}));
  u1 = rand(50, 1);                                   % "Standard Deviation (MOE-MT-amber)"
  u2 = rand(50, 1);                                   % second draws for "(MOE-MT-garf)"
  for j = 1:numel(rows)
    r = rows(j);
    sd_amber = 2/9 * u1(j);
    sd_garf  = (2/9 * u1(j) + 2/9 * u2(j) + 1/9) / 3;
    % Table S9 ligand 59 prints the amber value generated for ligand 62 (not claimed); blanks skipped
    if ~isempty(pub_amber{r}) && ~(strcmp(tables{t}, 'S9') && strcmp(lig{r}, '59'))
      claimed = claimed + 1;
      reproduced = reproduced + strcmp(sprintf('%.4f', sd_amber), pub_amber{r});
    end
    if ~isempty(pub_garf{r})
      claimed = claimed + 1;
      reproduced = reproduced + strcmp(sprintf('%.4f', sd_garf), pub_garf{r});
    end
  end
end
fprintf('%d of %d claimed standard-deviation cells reproduced in MATLAB/Octave.\n', reproduced, claimed);
if reproduced ~= claimed
  exit(1);
end
