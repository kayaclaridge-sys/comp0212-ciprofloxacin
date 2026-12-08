function pop = load_population()
% read the five data files once, plus the settings
% run from the repo root

% who gets kidney infections - hes 2024-25, icd-10 N10
pop.bands = readtable('data/hes_n10_adult_age_bands.csv');
sex = readtable('data/hes_n10_sex.csv');
pop.p_male = sex.episodes(strcmp(sex.sex, 'M')) / sum(sex.episodes);   % 0.231

% real adults - nhanes 2017-2020, crcl <= 30 get a reduced dose so left out
nhanes = readtable('data/nhanes_adults_crcl.csv');
pop.nhanes = nhanes(nhanes.crcl_cockcroft_gault_mlmin > 30, :);

% real dose timings - late = more than 2 h late
dev = readmatrix('data/dose_timing_deviation_hours.csv');
pop.late = dev(dev > 2);
pop.ontime = dev(dev <= 2);
pop.p_late = numel(pop.late) / numel(dev);   % 788/4551

% settings - change one line for the sensitivity runs
pop.rho = 0.55;       % missed-dose stickiness, from missed_dose_transitions.csv
pop.days = 12;        % course length
pop.f_r = 0.44;       % share of clearance done by the kidneys
pop.crclRef = 125;    % volunteers' crcl, mL/min

assert(numel(pop.late) == 788, 'expected 788 late delays');
assert(numel(pop.ontime) == 3763, 'expected 3763 on-time deviations');
end
