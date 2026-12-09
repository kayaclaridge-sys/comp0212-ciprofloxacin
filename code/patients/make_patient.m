function pt = make_patient(rs, pop, CLfit)
% one simulated patient
% always 5 random numbers so the stream stays in step
% CLfit = kaya's params.pk.CL

u = rand(rs, 1, 5);

% age band, in proportion to hes episodes
share = pop.bands.episodes / sum(pop.bands.episodes);
pt.band = find(u(1) < cumsum(share), 1);

% sex
pt.male = u(2) < pop.p_male;

% a real nhanes adult of that sex and band, picked by survey weight
% nhanes tops out at 80, so 80+ bands use the age-80 people
lo = min(pop.bands.age_lo(pt.band), 80);
hi = min(pop.bands.age_hi(pt.band), 80);
nh = pop.nhanes;
ok = (nh.sex_1M_2F == 1) == pt.male & nh.age_yr >= lo & nh.age_yr <= hi;
w = nh.survey_weight(ok);
idx = find(ok);
k = idx(find(u(3) < cumsum(w) / sum(w), 1));
pt.age = nh.age_yr(k);
pt.weight_kg = nh.weight_kg(k);
pt.crcl = nh.crcl_cockcroft_gault_mlmin(k);

% own clearance - kidney part scales with crcl, capped at 150
pt.CL = CLfit * (pop.f_r * min(pt.crcl, 150) / pop.crclRef + (1 - pop.f_r));

% bacteria at diagnosis - log10 cfu/g ~ N(5, 0.5) cut at +-2.5 sd, x 340 g kidney
Phi = @(x) 0.5 * erfc(-x / sqrt(2));
p = Phi(-2.5) + u(4) * (Phi(2.5) - Phi(-2.5));
z = -sqrt(2) * erfcinv(2 * p);
pt.N0 = 10^(5 + 0.5*z) * 340;
if ~isempty(pop.N0), pt.N0 = pop.N0; end   % fixed size, u(4) still drawn

% u(5) spare
end
