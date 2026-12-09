function pop = load_population()
% read the patient data once, plus the settings
% run from the repo root
d = load('data/patients.mat');

% who gets kidney infections - hes 2024-25, icd-10 N10
pop.bands = d.bands;
pop.p_male = d.sex.episodes(strcmp(d.sex.sex, 'M')) / sum(d.sex.episodes);   % 0.231

% real adults - nhanes 2017-2020, crcl <= 30 get a reduced dose so left out
pop.nhanes = d.nhanes(d.nhanes.crcl_cockcroft_gault_mlmin > 30, :);

% real dose timings - late = more than 2 h late
dev = d.dev;
pop.late = dev(dev > 2);
pop.ontime = dev(dev <= 2);
pop.p_late = numel(pop.late) / numel(dev);   % 788/4551

% settings - change one line for the sensitivity runs
pop.rho = 0.55;       % missed-dose stickiness, from d.transitions (check_data)
pop.days = 12;        % course length
pop.f_r = 0.44;       % share of clearance done by the kidneys
pop.crclRef = 125;    % volunteers' crcl, mL/min
pop.N0 = 3.4e7;       % bacteria at diagnosis, typical (1e5/g x 340 g); [] = random per patient

assert(numel(pop.late) == 788, 'expected 788 late delays');
assert(numel(pop.ontime) == 3763, 'expected 3763 on-time deviations');
end
