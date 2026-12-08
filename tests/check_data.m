clear; clc; close all;
addpath(genpath('code'))

pop = load_population();
fprintf('hes episodes %d (8077), male share %.3f (0.231)\n', sum(pop.bands.episodes), pop.p_male)
nh = readtable('data/nhanes_adults_crcl.csv');
fprintf('nhanes adults %d, kept %d (8080), removed %d (61)\n', height(nh), height(pop.nhanes), height(nh) - height(pop.nhanes))
fprintf('dose timings %d, late %d (788), on time %d (3763), p_late %.3f\n', ...
    numel(pop.late) + numel(pop.ontime), numel(pop.late), numel(pop.ontime), pop.p_late)

% stickiness from the day-to-day counts
tr = readtable('data/missed_dose_transitions.csv');
pTM = tr.from_taken_to_missed / (tr.from_taken_to_taken + tr.from_taken_to_missed);
pMT = tr.from_missed_to_taken / (tr.from_missed_to_taken + tr.from_missed_to_missed);
fprintf('pTM %.3f, pMT %.3f, rho %.3f (0.55)\n', pTM, pMT, 1 - pTM - pMT)

figure
subplot(1,3,1)
bar(pop.bands.episodes)
xticks(1:height(pop.bands)); xticklabels(string(pop.bands.age_lo)); xtickangle(90)
xlabel('Age band (from)'); ylabel('N10 episodes'); title('HES age')
subplot(1,3,2)
histogram(pop.nhanes.crcl_cockcroft_gault_mlmin)
xlabel('CrCl (mL/min)'); ylabel('Adults'); title('NHANES CrCl > 30')
subplot(1,3,3)
histogram([pop.ontime; pop.late])
xlabel('Hours late (-ve = early)'); ylabel('Doses'); title('Dose timing')
