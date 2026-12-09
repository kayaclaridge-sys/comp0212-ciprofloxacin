clear; clc; close all;
addpath(genpath('code'))

pop = load_population();
pop.N0 = [];   % check the random draw
P = fit_params();
n = 10000;

rs = RandStream('mrg32k3a', 'Seed', 2026);
band = zeros(n,1); male = zeros(n,1); crcl = zeros(n,1); CL = zeros(n,1); N0 = zeros(n,1);
for i = 1:n
    rs.Substream = 2*i - 1;
    pt = make_patient(rs, pop, P.pk.CL);
    band(i) = pt.band; male(i) = pt.male; crcl(i) = pt.crcl; CL(i) = pt.CL; N0(i) = pt.N0;
end

fprintf('male share %.3f (0.231)\n', mean(male))
hes = pop.bands.episodes / sum(pop.bands.episodes);
sim = histcounts(band, 0.5:1:height(pop.bands)+0.5)' / n;
fprintf('age bands, biggest gap from hes %.2f points (about 1 or less)\n', 100*max(abs(sim - hes)))
fprintf('min crcl %.1f (> 30)\n', min(crcl))
fprintf('N0 %.3g to %.3g (1.9e6 to 6.0e8)\n', min(N0), max(N0))
fprintf('CL median %.1f L/h, %.1f to %.1f\n', median(CL), min(CL), max(CL))

% worked clearance examples from the guide
f = @(c) P.pk.CL * (pop.f_r * min(c, 150) / pop.crclRef + (1 - pop.f_r));
fprintf('CL at crcl 110, 60, 200: %.2f %.2f %.2f (39.15 31.87 44.97)\n', f(110), f(60), f(200))

% same stream position, same patient
rs.Substream = 13; a = make_patient(rs, pop, P.pk.CL);
rs.Substream = 13; b = make_patient(rs, pop, P.pk.CL);
fprintf('patient 7 made twice identical: %d (1)\n', isequal(a, b))
