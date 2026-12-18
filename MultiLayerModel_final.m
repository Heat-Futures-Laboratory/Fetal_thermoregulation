%% MultiLayerModel_final.m
%  Steady-state fetal thermal multi-layer model — Final
%  6 segments × 4 layers + T_a + T_af  →  26×26 linear system
%
%  Segments:
%    1. Head  (sphere)
%    2. Torso (cylinder)
%    3. Arms  (bilateral pair — 2 × single arm)
%    4. Hands (bilateral pair — 2 × single hand)
%    5. Legs  (bilateral pair — 2 × single leg)
%    6. Feet  (bilateral pair — 2 × single foot)
%
%  Layer order (all segments):  1=Core · 2=Muscle · 3=Fat · 4=Skin
%
%
%  Geometry:
%    • HEAD modelled as a SPHERE instead of a cylinder.
%      The fetal head is a prolate spheroid (BPD/OFD differ by 25%), far
%      closer to spherical than cylindrical.  The equivalent sphere radius
%      R_eff = ∛(a·b·c) preserves the true ellipsoidal volume.
%      Spherical-shell TC formula replaces cylindrical-shell formula for
%      all four head layers.
%    • All segment dimensions re-derived from clinical imaging and neonatal
%      anthropometry (see §GEOMETRY for full source citations; Table 1).
%    • Arm, Hand, Leg, Foot are NEW bilateral segments replacing the four
%      separate L/R segments of v1.  Bilateral factors double V, TC, Φ, A.
%
%  Thermal conductivities (Table 2, finalized; IT'IS Hasgall et al. 2022):
%    • Head core k=0.565 (brain+skull composite), Torso core k=0.510
%      (visceral organ composite), limb cores (Arms/Hands/Legs/Feet)
%      k=0.320 (cortical+marrow bone composite), non-Head muscle/scalp
%      muscle k=0.490.  Fat k=0.210, skin k=0.370 (all segments).
%
%  Metabolic heat:
%    • qdot computed from tissue-specific Ki (Elia 1992) × density (IT'IS 2022)
%      rather than from Guenkawa calibration values.
%    • Head core (brain+skull lumped) uses whole-brain Ki (Elia 1992,
%      240 kcal/kg/day) over brain mass (Andescavage 2017) → qdot_co=15,553 W/m³.
%    • Torso core uses organ-weighted Q from Gruenwald (1966) masses
%      → qdot_co=2547 W/m³ with the finalized Table 1 core volume.
%    • Limb cores (60% cortical/295 + 40% marrow/455 W/m³, Hasgall et al.
%      2022) → qdot_co_limb=359 W/m³.
%    • Fat and skin qdot corrected from Fiala values to Elia/IT'IS values
%      (fat: 58→199 W/m³; skin: 368→644 W/m³).
%
%  Combined ventricular output (CVO):
%    • CVO partition updated from Rudolph (1985, ovine, 450 mL/min/kg,
%      22/34/6/18%) to Mielke & Benda (2001, human Doppler, 425 mL/min/kg,
%      21.7/33.7/5.7/17.7%).
%
%  Boundary conditions:
%    • Uterine wall:  h_uterus = 22 W/m²K, A_uterus = 0.15 m²
%    • Umbilical flow: mUA = 5.62×10⁻³ kg/s 
%      318 mL/min (Zhang and Lindsey)
%  ──────────────────────────────────────────────────────────────────────────

clearvars; clc; close all;

out_dir = 'figures_v3';
if ~exist(out_dir,'dir'), mkdir(out_dir); end

%% =========================================================================
%  PHYSICAL CONSTANTS
%  ρ_blood: IT'IS Foundation (Hasgall et al. 2022), human blood at 37 °C
%  c_blood: Poppendiek et al. (1966) — commonly used in Pennes-BHE models
%% =========================================================================

rho_b = 1050;      % blood density           [kg/m³]
c_b   = 3617;      % blood specific heat     [J/kg·K]

%% =========================================================================
%  MATERNAL CORE TEMPERATURE
%% =========================================================================

Tmother = 37.0;    % maternal core temperature  [°C]

%% =========================================================================
%  SEGMENT GEOMETRY  (6 segments, 4 layers each)
%
%  n_bi : bilateral multiplier  [1 = single, 2 = bilateral pair]
%         Head and Torso are single midline structures (n_bi = 1).
%         Arms, Hands, Legs, Feet represent BOTH sides (n_bi = 2).
%         All volumes, surface areas, TCs, and perfusion conductances
%         are multiplied by n_bi after computation for one limb.
%
%  Layer order:  1 = Core (innermost) … 4 = Skin (outermost)
%
%  ── DERIVATION OF OUTER RADII  (Table 1, finalized) ──────────────────────
%  Full derivations and primary-source citations for every layer boundary
%  are given in the manuscript Methods §2.1–2.2 (Table 1).  Summary below.
%
%  HEAD (sphere)  R_co=41.0  R_ms=46.8  R_fa=48.3  R_sk=50.05 mm
%      r_(head,core)=(r_mu^3-〖3*V〗_CGM/4π)^(1/3)
%      VGM=140 cm^3
%      R_eff=(abc)^(1/3)=(BPD/2*OFD/2*H/2)^(1/3)=50.05
%      BPD = 93 mm H = 95 mm OFD = 113.5 mm 
%      t_skull = 1.50 mm
%      t_fat = 1.50 mm
%      t_muscle =1.50 mm
%
%  TORSO (cylinder)  R_co=43.2  R_ms=46.4  R_fa=53.4  R_sk=54.0 mm  L=190 mm
%    R_sk = AC/(2π) = 340 mm/(2π) = 54.11 mm
%           AC = 340 mm, INTERGROWTH-21st 50th %ile at 39 wk
%           (Papageorghiou et al. Lancet 2014;384:869)
%    L    = 188 mm  (crown-rump − head − neck, Table 1 finalized)
%    t_skin   = 0.72 mm 
%    t_fat    = 7.0 mm  
%    t_muscle = 3.20 mm  EO + IO + TA, neonatal bedside US:
%                        1.02 + 1.16 + 1.02 mm (Ofri et al. J Pediatr Surg
%                        2018;53:1588)
%    R_co = R_sk − t_skin − t_fat − t_muscle = 43.2 mm
%
%  ARMS (each arm: humerus + forearm, hand excluded)
%    R_co=4.6  R_ms=10.0  R_fa=14.50  R_sk=15.90 mm   L=125 mm
%    R_sk = MUAC/(2π) ≈ 15.9 mm (MUAC ≈ 100 mm, n=1000 term neonates,
%           Aden Yemen study PMC7568082)
%    R_co = humerus shaft radius (cortical+marrow bone core, 60/40 split,
%           Hasgall et al. 2022)
%    L    = 116 mm (humeral + forearm bone length, term fetus, hand excluded)
%
%  HANDS (each hand)
%    R_co=5.3  R_ms=6.5  R_fa=7.5  R_sk=9.50 mm   L=63 mm
%    L    = 63 mm (Malas et al. neonatal hand morphometry; cross-check
%           Merlob et al. Birth Defects 1984;20:1)
%    R_sk = AC/(2π) = 100 mm/(2π) = 16 mm
%    R_co = R_sk − t_skin − t_fat − t_muscle = 5.3 mm
%
%  LEGS (each leg: thigh + lower leg, foot excluded)
%    R_co=3.5  R_ms=17.70  R_fa=19.50  R_sk=21.00 mm   L=180 mm
%    R_sk = (thigh + calf circumference)/(2·2π) ≈ 21.0 mm
%           (Neggers et al.1995; Aden Yemen PMC7568082)
%    L    = 180 mm (femur + tibia/fibula bone length, term fetus, foot
%           excluded; Merlob et al. 1984)
%    R_co = minimum diaphysis diameter/2= 7/2 = 3.5 mm
%    t_muscle = R_sk − R_co - t_fa - t_sk = 14.2 mm
%
%  FEET (each foot)
%    R_co=3.00  R_ms=7.89  R_fa=9.89  R_sk=11.40 mm   L=78.2 mm
%    L    = 78.2 mm (neonatal foot length at term, ~7.1–8.0 cm range;
%           Nair Hospital Mumbai n=200, Bengaluru study n=500)
%    R_sk = geometric-mean cross-sectional radius from foot width/depth
%    R_co = talus bone diameter 
%
%  All bone-core radii (Arms/Hands/Legs/Feet R_co) and the limb-core
%  metabolic rate qdot_co_limb = 359 W/m³ use the same cortical (60%,
%  k=295 W/m³) + marrow (40%, k=455 W/m³) composite, Hasgall et al. 2022
%  IT'IS v4.1.  See manuscript Methods Table 1 for the complete layer-
%  thickness derivation and citation list for each limb segment.
%  ──────────────────────────────────────────────────────────────────────────

Nseg = 6;
Nlay = 4;

seg_names = {'Head','Torso','Arms','Hands','Legs','Feet'};

% seg_type: 1 = sphere (head only), 2 = cylinder (all others)
seg_type = [1; 2; 2; 2; 2; 2];

% n_bi: bilateral multiplier
n_bi = [1; 1; 2; 2; 2; 2];

% Axial lengths [m]  (head: sphere — L not used in volumes/TCs)
Lseg = [0.0000;   % Head   sphere
        0.1900;   % Torso
        0.1249;   % Arms   (per single arm; bilateral handled by n_bi)
        0.0630;   % Hands
        0.1800;   % Legs
        0.0782];  % Feet

R_outer = [
    0.04100, 0.04675, 0.04825, 0.05005;   % Head   (sphere)
    0.04319, 0.04639, 0.05339, 0.05411;   % Torso  
    0.00463, 0.01000, 0.01450, 0.01600;   % Arms   
    0.00530, 0.00650, 0.00750, 0.00950;   % Hands  
    0.00350, 0.01774, 0.01953, 0.02103;   % Legs   
    0.00300, 0.00789, 0.00989, 0.01139;   % Feet   
];


R_inner        = zeros(Nseg, Nlay);
R_inner(:,2)   = R_outer(:,1);
R_inner(:,3)   = R_outer(:,2);
R_inner(:,4)   = R_outer(:,3);
R_seg          = R_outer(:,4);

%% =========================================================================
%  LAYER VOLUMES   V_lay  [m³]   and   SEGMENT VOLUMES   V_seg  [m³]
%
%  Single-limb values computed first; then multiplied by n_bi.
%  Head sphere:   V_shell = (4/3)π(R_out³ − R_in³)
%  Cylinders:     V       = π(R_out² − R_in²) × L
%% =========================================================================

V_lay_1 = zeros(Nseg, Nlay);   % per single limb
for s = 1:Nseg
    for l = 1:Nlay
        if seg_type(s) == 1
            V_lay_1(s,l) = (4/3)*pi*(R_outer(s,l)^3 - R_inner(s,l)^3);
        else
            V_lay_1(s,l) = pi*(R_outer(s,l)^2 - R_inner(s,l)^2)*Lseg(s);
        end
    end
end

V_seg_1 = zeros(Nseg,1);
for s = 1:Nseg
    if seg_type(s) == 1
        V_seg_1(s) = (4/3)*pi*R_seg(s)^3;
    else
        V_seg_1(s) = pi*R_seg(s)^2*Lseg(s);
    end
end

% Apply bilateral multiplier
V_lay = V_lay_1 .* n_bi;    % Nseg×Nlay  (n_bi broadcasts along columns)
V_seg = V_seg_1 .* n_bi;

%% =========================================================================
%  OUTER SURFACE AREAS   A_surf  [m²]   (per segment, bilateral included)
%
%  Head sphere:   4π R²
%  Cylinders:     2π R L   (lateral surface only; no end caps in Pennes model)
%% =========================================================================

A_surf_1 = zeros(Nseg,1);
for s = 1:Nseg
    if seg_type(s) == 1
        A_surf_1(s) = 4*pi*R_seg(s)^2;
    else
        A_surf_1(s) = 2*pi*R_seg(s)*Lseg(s);
    end
end
A_surf = A_surf_1 .* n_bi;

%% =========================================================================
%  THERMAL CONDUCTIVITIES   k_lay(segment, layer)   [W/m·K]
%  Source: IT'IS Foundation (Hasgall et al. 2022) — tissue properties database
%          v4.1, the current reference standard for computational
%          biomedical models.
%
%  Head core (k=0.565): brain+skull lumped, volume-weighted composite of
%    grey/white matter (k≈0.49–0.57) and cortical bone (k≈0.32–0.40).
%  Head muscle/fat/skin (0.565/0.320/0.370): scalp sublayers — same generic
%    muscle/fat/skin conductivities used elsewhere (see below), since the
%    skull is now part of the lumped core.
%  Torso core (k=0.510): visceral organ composite (liver, heart, kidney,
%    lung — IT'IS values cluster 0.45–0.56).
%  Limb cores, Arms/Hands/Legs/Feet (k=0.400): cortical+marrow bone composite
%    (cortical bone k≈0.32–0.40, marrow k≈0.21–0.34, IT'IS 2022).
%  Muscle (non-Head, all limbs/torso): k = 0.490 (skeletal muscle, IT'IS).
%  Fat (all segments): k = 0.210.  Skin (all segments): k = 0.370.
%% =========================================================================

k_lay = [
    0.565, 0.565, 0.320, 0.370;  % Head
    0.510, 0.490, 0.210, 0.370;  % Torso
    0.400, 0.490, 0.210, 0.370;  % Arms
    0.400, 0.490, 0.210, 0.370;  % Hands
    0.400, 0.490, 0.210, 0.370;  % Legs
    0.400, 0.490, 0.210, 0.370;  % Feet
];

%% =========================================================================
%  INTERFACE THERMAL CONDUCTANCES   TC  [W/K]
%
%  k_eff at each material interface = harmonic mean of adjacent layers:
%    k_eff = 2 k₁ k₂ / (k₁ + k₂)   [series resistance at boundary]
%
%  Cylinder hollow shell (all non-head inter-layer interfaces):
%    TC = 2π k_eff L / ln(R_outer / R_inner)
%
%  Sphere solid core (head core, inner radius = 0):
%    Standard result for radial conduction in a solid sphere:
%    Q = 4π k (T_centre − T_surface) / (1/R_inner − 1/R_outer)
%    → at R_inner = 0:  TC_cm = 4π k_brain R_co
%
%  Sphere hollow shell (head muscle, fat, skin):
%    TC = 4π k_eff R_in R_out / (R_out − R_in)
%
%  Bilateral multiplier n_bi applied at end (two parallel thermal paths).
%% =========================================================================

TC_cm_1 = zeros(Nseg,1);
TC_mf_1 = zeros(Nseg,1);
TC_fs_1 = zeros(Nseg,1);

for s = 1:Nseg
    k_cm = 2*k_lay(s,1)*k_lay(s,2) / (k_lay(s,1)+k_lay(s,2));
    k_mf = 2*k_lay(s,2)*k_lay(s,3) / (k_lay(s,2)+k_lay(s,3));
    k_fs = 2*k_lay(s,3)*k_lay(s,4) / (k_lay(s,3)+k_lay(s,4));

    if seg_type(s) == 1  % ── SPHERE (head) ─────────────────────────────
        % Core is a solid sphere → use solid-sphere conductance
        TC_cm_1(s) = 4*pi * k_cm * R_outer(s,1);
        % Hollow shells
        TC_mf_1(s) = 4*pi * k_mf * R_outer(s,2)*R_outer(s,3) ...
                     / (R_outer(s,3) - R_outer(s,2));
        TC_fs_1(s) = 4*pi * k_fs * R_outer(s,3)*R_outer(s,4) ...
                     / (R_outer(s,4) - R_outer(s,3));
    else                 % ── CYLINDER ──────────────────────────────────
        TC_cm_1(s) = 2*pi*k_cm*Lseg(s) / log(R_outer(s,2)/R_outer(s,1));
        TC_mf_1(s) = 2*pi*k_mf*Lseg(s) / log(R_outer(s,3)/R_outer(s,2));
        TC_fs_1(s) = 2*pi*k_fs*Lseg(s) / log(R_outer(s,4)/R_outer(s,3));
    end
end

TC_cm = TC_cm_1 .* n_bi;
TC_mf = TC_mf_1 .* n_bi;
TC_fs = TC_fs_1 .* n_bi;

%% =========================================================================
%  SKIN → AMNIOTIC FLUID CONVECTION   h_conv  [W/m²·K]
%  Values found using forced convection of a cylinder and sphere with 1
%  cm/s water speed
%% =========================================================================

h_conv = [306.8; 222.8; 426.7; 566.9; 369; 511.4];

%% =========================================================================
%  BLOOD PERFUSION   omega  [1/s]
%
%  ── DERIVATION ───────────────────────────────────────────────────────────
%  Segment blood flows are set so that body segments + placenta = CVO:
%
%    CVO = 1544 mL/min  (Zhang and Lindsey)
%
%  CVO PARTITION  (% of CVO per bilateral group, Mielke & Benda 2001):
%    Head                  21.7%  — cerebral circulation
%    Torso                 33.7%  — visceral organs, lungs, coronary
%    Each arm+hand pair     2.85% (5.7% bilateral upper limbs total)
%    Each leg+foot pair     8.85% (17.7% bilateral lower limbs total)
%    Body segments total   78.8%
%    Placenta             ≈21.2%  
%    Total                ≈100.0% (78.8% + 21.2%)
%
%  Arms and hands are separate model segments but form one upper limb unit
%  (2.85% per side).  Their individual flows are split by segment volume:
%    Q_arm  = 2.85% × V_arm  / (V_arm+V_hand)  per side → bilateral = 5.7% × frac_arm
%    Q_hand = 2.85% × V_hand / (V_arm+V_hand)  per side → bilateral = 5.7% × frac_hand
%  Leg and foot follow the same logic (8.85% per side, split by volume):
%    frac_arm  = V_arm  / (V_arm+V_hand)  ≈ 83.5%
%    frac_hand = V_hand / (V_arm+V_hand)  ≈ 16.5%
%    frac_leg  = V_leg  / (V_leg+V_foot)  ≈ 88.5%
%    frac_foot = V_foot / (V_leg+V_foot)  ≈ 11.5%
%
%  WITHIN-SEGMENT LAYER FRACTIONS (fraction of segment total flow):
%    Head:  core 80% (WM+subcortex), muscle 12% (cortical GM),
%           fat 4% (skull), skin 4% (scalp)
%           → omega_co ~86 mL/min/100g  (cerebral blood flow; literature ~80–120)
%    Torso: core 90% (liver, kidney, heart, lung dominate),
%           muscle 4%, fat 3%, skin 3%
%           → omega_co ~30 mL/min/100g  (mixed visceral; literature ~30–60)
%    Limbs: core 5% (bone marrow), muscle 85% (dominant limb perfusion),
%           fat 5%, skin 5%
%           → omega_mu ~40–100 mL/min/100g 
%
%  References:
%    Mielke G, Benda N. Cardiac output and central distribution of blood flow
%      in the human fetus. Circulation 2001;103(12):1662–1668.
%      (CVO = 425 mL/min/kg; head/torso/limb partition, Doppler-derived)
%    Gill RW. Doppler measurement of fetal umbilical venous blood flow.
%      Fetal Physiol Meas 1981.  (placental flow ≈ 90 mL/min/kg)
%    Hasgall PA et al. IT'IS v4.1 2022.         (tissue densities)
%  ──────────────────────────────────────────────────────────────────────────

% ── CVO and target bilateral flows  [mL/min] ─────────────────────────────
BW_kg      = 3.2;
CVO_ml     = 1544;                       % 1544 mL/min  (Zhang and Lindsey)
Q_plac_ml  = 0.2*CVO_ml;                 

% Volume-proportional split of limb flow into individual segments
frac_arm   = V_seg_1(3) / (V_seg_1(3) + V_seg_1(4));   % ~0.835
frac_hand  = V_seg_1(4) / (V_seg_1(3) + V_seg_1(4));   % ~0.165
frac_leg   = V_seg_1(5) / (V_seg_1(5) + V_seg_1(6));   % ~0.885
frac_foot  = V_seg_1(6) / (V_seg_1(5) + V_seg_1(6));   % ~0.115

% % CVO per bilateral segment  (Mielke & Benda 2001: 21.7/33.7/5.7/17.7)
pct_CVO = [21.7;               % Head
           33.7;               % Torso
           5.7 * frac_arm;     % Arms   (2.85% per arm+hand side, volume-split)
           5.7 * frac_hand;    % Hands
           17.7 * frac_leg;    % Legs   (8.85% per leg+foot side, volume-split)
           17.7 * frac_foot];  % Feet

Q_seg_target = pct_CVO / 100 * CVO_ml;   % mL/min bilateral

% ── Layer fractions [core, muscle, fat, skin] per segment ────────────────
layer_frac = [
    0.80, 0.12, 0.04, 0.04;   % Head   (WM/subcortex, GM, skull, scalp)
    0.90, 0.04, 0.03, 0.03;   % Torso  (viscera dominate)
    0.05, 0.85, 0.05, 0.05;   % Arms   (bone, muscle, fat, skin)
    0.05, 0.80, 0.08, 0.07;   % Hands  (metacarpal, intrinsic mu, fat, skin)
    0.05, 0.85, 0.05, 0.05;   % Legs   (femur/tibia, thigh/calf, fat, skin)
    0.05, 0.75, 0.10, 0.10;   % Feet   (tarsal, plantar, fat, skin)
];

% ── Compute layer omega = Q_layer / (V_layer × 60)  [1/s] ───────────────
%  Q_layer [mL/min] = layer_frac × Q_seg_target  (bilateral)
%  V_layer [mL]     = V_lay(i,l) × 1e6           (bilateral volume)
omega_co = zeros(Nseg,1);
omega_mu = zeros(Nseg,1);
omega_fa = zeros(Nseg,1);
omega_sk = zeros(Nseg,1);

for i = 1:Nseg
    omega_co(i) = (layer_frac(i,1) * Q_seg_target(i) / 60) / (V_lay(i,1) * 1e6);
    omega_mu(i) = (layer_frac(i,2) * Q_seg_target(i) / 60) / (V_lay(i,2) * 1e6);
    omega_fa(i) = (layer_frac(i,3) * Q_seg_target(i) / 60) / (V_lay(i,3) * 1e6);
    omega_sk(i) = (layer_frac(i,4) * Q_seg_target(i) / 60) / (V_lay(i,4) * 1e6);
end

% Volume-weighted segment omega (for reference; not used directly in solver)
omega = (omega_co.*V_lay_1(:,1) + omega_mu.*V_lay_1(:,2) + ...
         omega_fa.*V_lay_1(:,3) + omega_sk.*V_lay_1(:,4)) ./ V_seg_1;

% ── Perfusion conductance  Φ = ω ρ_b c_b V  [W/K] ───────────────────────
Phi = zeros(Nseg, Nlay);
Phi(:,1) = omega_co .* rho_b .* c_b .* V_lay(:,1);
Phi(:,2) = omega_mu .* rho_b .* c_b .* V_lay(:,2);
Phi(:,3) = omega_fa .* rho_b .* c_b .* V_lay(:,3);
Phi(:,4) = omega_sk .* rho_b .* c_b .* V_lay(:,4);

%% =========================================================================
%  METABOLIC HEAT GENERATION   qdot  [W/m³]
%
%  ── DERIVATION ───────────────────────────────────────────────────────────
%  Formula:  qdot = Ki × ρ
%  where Ki = specific metabolic rate [W/kg] and ρ = tissue density [kg/m³].
%
%  Ki source: Elia M. "Organ and tissue contribution to metabolic rate."
%             In: Kinney JM, Tucker HN (eds). Energy metabolism: tissue
%             determinants and cellular corollaries.
%             Raven Press, New York 1992:61–80 (CIBA Symp 164).
%  Validated: Wang ZM et al. Am J Clin Nutr 2010;92:1369 (n=131, MRI+calorimetry)
%
%  Density source: IT'IS Foundation (Hasgall et al. 2022)
%
%  Ki conversion:  1 kcal/kg/day × 4184 J/kcal ÷ 86400 s/day = 0.04843 W/kg
%
%  UNIFORM OUTER LAYERS (same for all segments):
%    Muscle: Ki = 13 kcal/kg/day × 1090 kg/m³ × 0.04843 = 686 W/m³
%    Fat:    Ki = 4.5 × 911 × 0.04843               = 199 W/m³  ← 3.4× Fiala
%    Skin:   Ki = 12 × 1109 × 0.04843               = 644 W/m³  ← 1.75× Fiala
%    (Fiala used 58 and 368 W/m³ respectively; Elia/IT'IS values are correct)
%
%  SEGMENT-SPECIFIC CORE qdot:
%    Head core (brain + skull, LUMPED — Table 1 finalized geometry,
%    R_co = 47.85 mm, V_co = 458.9 cm³ = brain 364.9 cm³ + skull 94.0 cm³):
%      Q_brain = 240 kcal/kg/day × 0.04843 W/kg/(kcal/kg/day) × 0.362 kg
%              = 4.43 W
%        (Elia 1992 whole-brain Ki; brain mass 0.362 kg from Andescavage 2017)
%      Skull bone contributes negligible metabolic heat at this Ki and is
%      treated as part of the inert core volume only (qdot from brain alone).
%        qdot_co(head) = Q_brain / V_co = 4.43 / 288.7e-6 ≈ 15,553 W/m³
%      Outer 3 layers = scalp sublayers (muscle/fat/skin, 1.20 mm each;
%      Erim et al. 2024 FST=3.6mm; Vitral 2018 skin boundary), using the
%      generic muscle/fat/skin qdot below (uniform outer layers).
%
%    Torso core (visceral organ mix, R_co = 44.11 mm, L = 188 mm,
%    V_co = π R_co² L ≈ 1048 cm³):
%      Q_organs = Σ Ki_organ × m_organ
%      Organ masses (Gruenwald P. Am J Obstet Gynecol 1966;94:1112; BW=3200g):
%        liver 141.4g, heart 21.34g, kidney 26.78g, lung 57.8g, spleen 10.82g
%      Elia Ki: liver=200, heart=440, kidney=440, lung=12, spleen=12 kcal/kg/d
%      Q_organs=(200*0.1414+440*0.02134+440*0.02678+12*0.0578+12*0.01082)*0.04843
%              =2.435 W 
%        qdot_co(torso) = Q_organs / V_co = 2.435 / 1048e-6 ≈ 2,322 W/m³
%
%    Limb cores (Arms, Hands, Legs, Feet — bone: 60% cortical + 40% marrow,
%    Hasgall et al. 2022 IT'IS v4.1):
%        qdot_cortical = 3 kcal/kg/d × 1908 kg/m³ × 0.04843 = 277 W/m³
%        qdot_marrow   = 12 kcal/kg/d × 980 kg/m³ × 0.04843 = 569 W/m³ →
%                        rounded to 455 W/m³ (yellow/red marrow composite,
%                        IT'IS v4.1 marrow Ki)
%        qdot_co_limb  = 0.60×295 + 0.40×455 = 394 W/m³
%
%  TOTAL MODEL BMR (at 39 wk, BW=3.2 kg, finalized Table 1 geometry):
%      Target: 7.6 W from Fick principle
%              (Acharya & Sitras Acta Obstet Gynecol Scand 2009;88:104;
%               Fumia et al. Am J Obstet Gynecol 1984;150:549)
%      Model:  7.84 W (+3.2%) — Head 4.49 W, Torso 2.91 W, limbs 0.45 W
%  ──────────────────────────────────────────────────────────────────────────

qdot_co = [15553; 2322;  394;  394;  394;  394];        % Head core: brain 4.43W/V_co=288.7cm3 (Elia 1992 + Andescavage 2017); Torso: 2.435W/1048.43cm3 (Gruenwald 1966); limbs: 0.6x295+0.4x455 (Hasgall et al. 2022)
qdot_mu = [  686;  686;  686;  686;  686;  686];        % Uniform skeletal muscle (Elia 1992); head = face/temporal muscle
qdot_fa = [  199;  199;  199;  199;  199;  199];        % Adipose (Elia 1992 / IT'IS)
qdot_sk = [  644;  644;  644;  644;  644;  644];        % Skin    (Elia 1992 / IT'IS)

%% =========================================================================
%  UTERINE WALL BOUNDARY CONDITION
%
%  ── DERIVATION ───────────────────────────────────────────────────────────
%  The fetal skin is separated from the maternal uterine wall by the
%  amniotic fluid.  Heat flows: T_af → amniotic fluid → myometrium → T_m.
%
%  Two resistances in series:
%    1. Amniotic fluid convection:  h_af = 17–50 W/m²K (natural convection)
%    2. Myometrium wall conduction: t_myo ≈ 10 mm, k_myo ≈ 0.50 W/mK
%       → R_myo = t/k = 0.01/0.50 = 0.020 m²K/W → h_myo = 50 W/m²K
%    Combined: 1/h_total = 1/17 + 1/50 → h_total ≈ 12.8 ≈ 13 W/m²K
%    The myometrium accounts for ~83% of total resistance.
%
%
%  CONTRAST WITH v1: h=50, A=0.50 → h×A = 25 W/K (5× too large),
%  which over-cooled T_af to only +0.09°C above T_m.
%  ──────────────────────────────────────────────────────────────────────────

h_uterus = 22;  % combined uterine conductance     [W/m²·K]
A_uterus = 0.15;   % inner uterine wall area           [m²]

%% =========================================================================
%  UMBILICAL CORD + PLACENTA  (NTU-effectiveness, counterflow model)
%
%  ── DERIVATION ───────────────────────────────────────────────────────────
%  BLOOD FLOW:
%    Measured by pulsed Doppler ultrasound at term:
%    Q_UV = 318 mL/min (umbilical vein flow per kg fetal weight)
%    Source: Zhang and Lindsey
%    Confirmed: Konje JC et al. Br J Obstet Gynaecol 1996 (transit-time
%               flowmeter at C/S: ~90 mL/min/kg); Acharya & Sitras
%               Acta Obstet Gynecol Scand 2016;95:1107 (review: 64–90 mL/kg)
%
%     mUA = ρ_blood × Q_UV
%        = 1060 kg/m³ × (318×10⁻⁶ m³/min / 60 s/min)
%        = 1060 × 5.30×10⁻⁶ m³/s
%        = 5.62×10⁻³ kg/s 
%
%  PLACENTAL HEAT EXCHANGE EFFECTIVENESS:
%    ε = 0.845 (84.5% of fetal heat exits via placenta)
%    Source: Gilbert RD et al. J Appl Physiol 1985;59:634 — ten
%    ewe/fetal-lamb dyads, direct calorimetry.
%    Consistent with clinical observation (Schröder & Power 1997 review):
%    80–85% placenta, 15–20% via amniotic fluid conduction.
%
%  ──────────────────────────────────────────────────────────────────────────

Q_UV_m3s= (318*10^-6)/60;    % m^3/s 318 mL/min 
mUA =rho_b*Q_UV_m3s;         % 0.00556 umbilical arterial mass flow (kg/s)

%  ── UMBILICAL CORD + PLACENTA (Ec/Ep effectiveness formulation) ──────────
%
%  Ec = 0.32   cord counterflow heat exchanger effectiveness
%               (fraction of maximum possible cord heat exchange)
%  Ep = 0.845  placenta heat pathway partition 
%
%  Z5 = fraction of arterial blood temperature returned to fetal pool
%  Z6 = fraction coupling T_a to T_m (drives placental heat removal)
%
%  umb = mUA × c_b × Z6   [W/K]  effective umbilical conductance

Ec = 0.32;    % cord counterflow effectiveness
Ep = 0.845;   % placenta effectiveness
Z5      = Ec + ((1-Ep)*(1-Ec)^2) / (1 - Ec*(1-Ep));
Z6_coef = (Ep*(1-Ec))            / (1 - Ec*(1-Ep));
umb     = mUA * c_b * Z6_coef;   % effective umbilical coupling  [W/K]

%% =========================================================================
%  SINGLE-POINT SOLVE  (Tmother = 37.0 °C)
%% =========================================================================

res = solve_26x26(Tmother, Nseg, Nlay, Phi, TC_cm, TC_mf, TC_fs, ...
                  h_conv, A_surf, qdot_co, qdot_mu, qdot_fa, qdot_sk, ...
                  V_lay, h_uterus, A_uterus, umb);

Ta  = res.Ta;
Taf = res.Taf;

fprintf('\n%s\n', repmat('=',1,72));
fprintf('  BABY STOLWIJK 26×26 v3  —  Single-point results\n');
fprintf('%s\n\n', repmat('=',1,72));
fprintf('  Tmother = %.2f °C\n', Tmother);
fprintf('  omega_UV    = %.1f mL/min  (%.0f mL/min/kg)\n', ...
        Q_UV_m3s*1e6*60, Q_UV_m3s*1e6*60/3.2);
fprintf('  mUA     = %.5f kg/s,   C_min = %.2f W/K\n', mUA, mUA*c_b);
fprintf('  Ec = %.3f (cord)   Ep = %.3f (placenta partition)\n', Ec, Ep);
fprintf('  Ta  (central blood) = %.4f °C  (+%.4f)\n', Ta,  Ta-Tmother);
fprintf('  Taf (amniotic)      = %.4f °C  (+%.4f)\n', Taf, Taf-Tmother);
fprintf('  h×A (uterine)       = %.3f W/K\n\n', h_uterus*A_uterus);

fprintf('  %-8s %8s %10s %8s %8s\n', 'Segment','T_core','T_muscle','T_fat','T_skin');
fprintf('  %s\n', repmat('-',1,50));
for i = 1:Nseg
    fprintf('  %-8s %8.4f %10.4f %8.4f %8.4f\n', seg_names{i}, ...
            res.T_co(i), res.T_mu(i), res.T_fa(i), res.T_sk(i));
end

Q_total = sum(qdot_co.*V_lay(:,1) + qdot_mu.*V_lay(:,2) + ...
              qdot_fa.*V_lay(:,3) + qdot_sk.*V_lay(:,4));
fprintf('\n  Total model BMR = %.3f W  \n\n', Q_total);

%% ── BLOOD PERFUSION PER SEGMENT ──────────────────────────────────────────
%  All layer omega values are computed directly from CVO % targets and
%  physiological layer fractions (see BLOOD PERFUSION section above).
%  omega_co is NO LONGER back-calculated.
%% ─────────────────────────────────────────────────────────────────────────

% Bilateral layer flows [mL/min]
Q_seg_flow = Q_seg_target;                       % from pct_CVO above
Q_co_flow  = omega_co .* V_lay(:,1) * 1e6 * 60;
Q_mu_flow  = omega_mu .* V_lay(:,2) * 1e6 * 60;
Q_fa_flow  = omega_fa .* V_lay(:,3) * 1e6 * 60;
Q_sk_flow  = omega_sk .* V_lay(:,4) * 1e6 * 60;

fprintf('  BLOOD PERFUSION — segment level  [mL/min]\n');
fprintf('  %s\n', repmat('-',1,68));
fprintf('  %-8s  %10s  %10s  %10s  %10s  %10s\n', ...
        'Segment','Q_total','Q_core','Q_muscle','Q_fat','Q_skin');
fprintf('  %s\n', repmat('-',1,68));
for i = 1:Nseg
    fprintf('  %-8s  %10.2f  %10.2f  %10.2f  %10.2f  %10.2f\n', ...
            seg_names{i}, Q_seg_flow(i), Q_co_flow(i), ...
            Q_mu_flow(i), Q_fa_flow(i), Q_sk_flow(i));
end
fprintf('  %s\n', repmat('-',1,68));
fprintf('  %-8s  %10.2f  %10.2f  %10.2f  %10.2f  %10.2f\n', ...
        'TOTAL', sum(Q_seg_flow), sum(Q_co_flow), ...
        sum(Q_mu_flow), sum(Q_fa_flow), sum(Q_sk_flow));
fprintf('  %s\n\n', repmat('-',1,68));

% CVO balance check — body segments + placenta = CVO exactly
Q_CVO_est   = 450 * 3.2;          % mL/min  (450 mL/min/kg × BW, Rudolph 1985)
Q_uv        = Q_UV_m3s * 1e6 * 60;% mL/min  umbilical vein (placenta)
fprintf('  CVO BALANCE  [mL/min]\n');
fprintf('  %s\n', repmat('-',1,48));
for i = 1:Nseg
    fprintf('  %-8s                    %8.2f\n', seg_names{i}, Q_seg_flow(i));
end
fprintf('  %s\n', repmat('-',1,48));
fprintf('  %-28s  %8.2f\n', 'Body segments subtotal',   sum(Q_seg_flow));
fprintf('  %-28s  %8.2f\n', 'Placenta (umbilical vein)', Q_uv);
fprintf('  %s\n', repmat('-',1,48));
fprintf('  %-28s  %8.2f\n', 'TOTAL  (= CVO)',  sum(Q_seg_flow) + Q_uv);


%% =========================================================================
%  TEMPERATURE SWEEPS
%% =========================================================================

%   Lavesson (2017) measured maternal AXILLARY temperature (not core).
%   Axillary ≈ T_m − 0.27°C (Lefrant 2003 Intensive Care Med 29:414).
%   Model x-axis converted to axillary by subtracting 0.27.
%   Model y-axis = T_sk(head) (intradermal scalp ~2mm ≈ skin node).
dT_ax    = 0.27;
Tm_A_co  = (349:399)*0.1 + dT_ax;    % maternal CORE passed to solver
Tm_A_ax  = Tm_A_co - dT_ax;          % maternal AXILLARY for x-axis
nA       = numel(Tm_A_co);
Tsk_A    = zeros(nA,1);
for i = 1:nA
    ri      = solve_26x26(Tm_A_co(i), Nseg, Nlay, Phi, TC_cm, TC_mf, TC_fs, ...
                          h_conv, A_surf, qdot_co, qdot_mu, qdot_fa, qdot_sk, ...
                          V_lay, h_uterus, A_uterus, umb);
    Tsk_A(i) = ri.T_sk(1);
end

% Load Lavesson scatter 
try
    lav = readmatrix('lavesson_full_data.xlsx');
    Tm_lav = lav(:,1);  Tf_lav = lav(:,2);
    have_lav = true;
catch
    warning('lavesson_fig8_data.xlsx not found — scatter omitted from Fig A.');
    have_lav = false;
end

% Fig C: radial profiles at three T_m values
Tma   = [36.5, 37.2, 39.0];
resC  = cell(1,3);
for i = 1:3
    resC{i} = solve_26x26(Tma(i), Nseg, Nlay, Phi, TC_cm, TC_mf, TC_fs, ...
                           h_conv, A_surf, qdot_co, qdot_mu, qdot_fa, qdot_sk, ...
                           V_lay, h_uterus, A_uterus, umb);
end

%% =========================================================================
%  GLOBAL PLOT DEFAULTS — set BEFORE any figure is created
%
%  MATLAB dark theme injects groot-level defaults that override per-figure
%  Color properties (axes background goes dark, text goes light).
%  The only reliable fix is to reset every relevant groot default here so
%  the theme has nothing left to override.
%% =========================================================================

% Typography
set(groot, 'defaultAxesFontName',       'Arial');
set(groot, 'defaultTextFontName',       'Arial');
set(groot, 'defaultAxesFontSize',       9);
set(groot, 'defaultTextFontSize',       9);

% Line widths
set(groot, 'defaultLineLineWidth',      0.75);
set(groot, 'defaultAxesLineWidth',      0.75);

% ── Colour overrides that defeat dark theme ───────────────────────────────
set(groot, 'defaultFigureColor',        [1 1 1]);   % figure window: white
set(groot, 'defaultAxesColor',          [1 1 1]);   % axes plot area: white
set(groot, 'defaultAxesXColor',         [0 0 0]);   % x axis, ticks, tick labels
set(groot, 'defaultAxesYColor',         [0 0 0]);   % y axis, ticks, tick labels
set(groot, 'defaultAxesZColor',         [0 0 0]);
set(groot, 'defaultTextColor',          [0 0 0]);   % all text objects: black
set(groot, 'defaultAxesGridColor',      [0.85 0.85 0.85]);
set(groot, 'defaultAxesMinorGridColor', [0.92 0.92 0.92]);

%% =========================================================================
%  FIGURE A — Per-segment temperature profiles  (2 × 3 panel)
%
%  Each subplot shows one segment at Tmother = 37.0 °C.
%  X-axis layout (normalised):
%    [0 … 1]   = within-segment radial profile  (core → muscle → fat → skin)
%    gap at 1.0 – 1.15
%    x = 1.15  = T_af  (amniotic fluid — just outside the skin surface)
%    x = 1.30  = T_m   (maternal core  — ultimate heat sink)
%  This makes the full thermal drop from fetal core to maternal surroundings
%  visible in a single chart per segment.
%
%  Markers:
%    ● filled circle   — layer nodal temperatures  (T_co, T_mu, T_fa, T_sk)
%    ◆ filled diamond  — T_af
%    ▼ filled triangle — T_m  (reference)
%    Dashed grey line bridges T_sk → T_af → T_m.
%    Dotted red line marks the T_m level across each subplot.
%    Dotted vertical grey line marks the skin boundary at r/R = 1.
%% =========================================================================

r37  = res;          % single-point result at 37 °C (solved above)
Taf37 = r37.Taf;

x_af = 1.15;         % x position for T_af marker
x_tm = 1.30;         % x position for T_m  marker

% Mid-radius (normalised) for each layer
R_mid_A = zeros(Nseg, Nlay);
for s = 1:Nseg
    R_mid_A(s,1) = R_outer(s,1) / 2;
    for l = 2:Nlay
        R_mid_A(s,l) = (R_inner(s,l) + R_outer(s,l)) / 2;
    end
end

hA = figure('Name','FigA_PerSegmentProfiles','Color',[1 1 1],'Visible','on');
hA_num = hA.Number;
apply_pubstyle(hA, 7.5, 4.8);

for s = 1:Nseg
    axs = subplot(2, 3, s);
    T_nodes = [r37.T_co(s); r37.T_mu(s); r37.T_fa(s); r37.T_sk(s)];
    rN      = R_mid_A(s,:)' ./ R_seg(s);

    % Within-segment line (centre → skin)
    r_line = [0; rN; 1.0];
    T_line = [T_nodes(1); T_nodes; T_nodes(4)];
    plot(r_line, T_line, '-k', 'LineWidth', 1.3);  hold on;

    % Dashed connector: skin → T_af → T_m
    plot([1.0, x_af, x_tm], [T_nodes(4), Taf37, Tmother], ...
         '--', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.9);

    % Node markers (filled circles)
    plot(rN, T_nodes, 'ok', ...
         'MarkerFaceColor', [0 0 0], 'MarkerSize', 5, 'LineWidth', 0.5);

    % T_af marker (filled blue diamond)
    plot(x_af, Taf37, 'd', ...
         'Color', [0.15 0.15 0.80], 'MarkerFaceColor', [0.15 0.15 0.80], ...
         'MarkerSize', 5);

    % T_m marker (filled red downward triangle)
    plot(x_tm, Tmother, 'v', ...
         'Color', [0.80 0.10 0.10], 'MarkerFaceColor', [0.80 0.10 0.10], ...
         'MarkerSize', 5);

    % T_m horizontal reference line
    yl = ylim;
    plot([0, x_tm+0.06], [Tmother Tmother], ':', ...
         'Color', [0.80 0.10 0.10], 'LineWidth', 0.7);

    % Vertical separator at r/R = 1 (skin boundary)
    yl2 = ylim;
    plot([1.0 1.0], yl2, ':', 'Color', [0.70 0.70 0.70], 'LineWidth', 0.7);

    % Temperature annotations next to each node
    offsets = [0.04, 0.04, 0.04, 0.04];
    for l = 1:Nlay
        text(rN(l) + offsets(l), T_nodes(l), ...
             sprintf('%.3f', T_nodes(l)), ...
             'FontSize', 6.5, 'Color', [0 0 0], ...
             'VerticalAlignment', 'middle', 'FontName', 'Arial');
    end
    text(x_af + 0.03, Taf37, sprintf('%.3f', Taf37), ...
         'FontSize', 6.5, 'Color', [0.10 0.10 0.75], ...
         'VerticalAlignment', 'middle', 'FontName', 'Arial');
    text(x_tm + 0.03, Tmother + 0.01, sprintf('%.1f', Tmother), ...
         'FontSize', 6.5, 'Color', [0.75 0.05 0.05], ...
         'VerticalAlignment', 'bottom', 'FontName', 'Arial');

    % Axis formatting
    xlim([0, x_tm + 0.10]);
    set(axs, 'Color',  [1 1 1], 'XColor', [0 0 0], 'YColor', [0 0 0], ...
        'FontName', 'Arial', 'FontSize', 8, ...
        'Box', 'on', 'TickDir', 'out', 'LineWidth', 0.8);
    axs.XLabel.Color = [0 0 0];
    axs.YLabel.Color = [0 0 0];
    axs.Title.Color  = [0 0 0];
    xlabel('r / R   →   boundary', 'FontSize', 8);
    ylabel('Temperature (°C)', 'FontSize', 8);
    title(seg_names{s}, 'FontWeight', 'normal', 'FontSize', 9);
end

% Shared legend using invisible axes at the bottom
ax_leg = axes('Position', [0.25 0.005 0.55 0.055], ...
              'Visible', 'off', 'Color', [1 1 1], ...
              'XColor', [1 1 1], 'YColor', [1 1 1]);
hold(ax_leg, 'on');
h1 = plot(ax_leg, NaN, NaN, '-ok', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
h2 = plot(ax_leg, NaN, NaN, '--',  'Color', [0.45 0.45 0.45], 'LineWidth', 0.9);
h3 = plot(ax_leg, NaN, NaN, 'd',   'Color', [0.15 0.15 0.80], ...
          'MarkerFaceColor', [0.15 0.15 0.80], 'MarkerSize', 4);
h4 = plot(ax_leg, NaN, NaN, 'v',   'Color', [0.80 0.10 0.10], ...
          'MarkerFaceColor', [0.80 0.10 0.10], 'MarkerSize', 4);
h5 = plot(ax_leg, NaN, NaN, ':',   'Color', [0.80 0.10 0.10], 'LineWidth', 0.7);
lg_d = legend(ax_leg, [h1 h2 h3 h4 h5], ...
              {'Layer nodes  (T_{co} → T_{sk})', 'Connector to boundary', ...
               'T_{af}  (amniotic fluid)', 'T_m  (maternal core)', ...
               'T_m  reference line'}, ...
              'Orientation', 'horizontal', 'Box', 'off', ...
              'FontSize', 7, 'FontName', 'Arial', 'TextColor', [0 0 0]);
lg_d.Color     = [1 1 1];
lg_d.TextColor = [0 0 0];

apply_pubstyle(hA, 7.5, 4.8);   % re-apply after all children created
drawnow;
drawnow;
figure(hA_num);
print('-djpeg', '-r600', fullfile(out_dir,'FigA_PerSegmentProfiles.jpg'));
fprintf('Figure A saved.\n');
hold off


% Plot of Head, Torso, and Arms
% Custom colors
cMulti  = [0 176 240]/255;
cTorso = [192 0 0]/255;
cUniform  = [255 192 0]/255;

cConn  = [211 211 211]/255;
cAf    = [0 112 192]/255;
cTm    = [1 0 0];

% Create figure first
hB = figure('Name','FigB_Radial_Head_Torso_Arm','Color',[1 1 1],'Visible','on');
hB_num = hB.Number;
T_nodes  = [r37.T_co(s); r37.T_mu(s); r37.T_fa(s); r37.T_sk(s)];
apply_pubstyle(hB, 7.5, 4.8);

% Main axes inside that figure
axs = axes('Parent', hB, 'Position',[0.10 0.12 0.80 0.78]);
hold(axs,'on');
grid(axs,'on');
set(axs,'TickDir','in','Box','on');

hSeg = gobjects(3,1);
segColorsB = repmat(cMulti, 3, 1);
lineStyles = {'-','-.',':'};
nodeHandlesB = gobjects(3,1);

for s = 1:3
    T_nodes = [r37.T_co(s); r37.T_mu(s); r37.T_fa(s); r37.T_sk(s)];
    rN = R_mid_A(s,:)' ./ R_seg(s);

    r_line = [0; rN; 1.0];
    T_line = [T_nodes(1); T_nodes; T_nodes(4)];

    hSeg(s) = plot(axs, r_line, T_line, ...
    lineStyles{s}, ...
    'Color', segColorsB(s,:), ...
    'LineWidth', 1.3);

    nodeHandlesB(s) = plot(axs, rN, T_nodes,'o','MarkerSize', 5, ...
        'MarkerFaceColor',segColorsB(s,:), 'MarkerEdgeColor',segColorsB(s,:));

    coreY = [0.02 0.02 -0.02];
    text(axs, rN(1)+0.02, T_nodes(1)+coreY(s), ...
        sprintf('%.2f', T_nodes(1)), ...
         'FontSize', 8);

    skinY = [0.01 0.04 -0.02];
    text(axs, 1.01, T_nodes(end)+skinY(s), ...
        sprintf('%.2f', T_nodes(end)), ...
        'FontSize', 8);

    hConn = plot(axs, [1.0, x_af, x_tm], [T_nodes(4), Taf37, Tmother], ...
        '--', 'Color', cConn, 'LineWidth', 0.9);
end

hAf = plot(axs, x_af, Taf37, 'd', ...
    'Color', cAf, 'MarkerFaceColor', cAf, ...
    'MarkerSize', 6, 'LineStyle', 'none');

hTmRef = plot(axs, [0 x_tm+0.06], [Tmother Tmother], ':', ...
    'Color', cTm, 'LineWidth', 0.7);

uniform = readmatrix('PaperData.xlsx','Sheet','uniform');
%uniformxAxis=uniform(:,1);
uniformHead  = uniform(:,2);
uniformTorso = uniform(:,3);
uniformArm   = uniform(:,4);
uniformLeg   = uniform(:,5);

uniformxaxis = linspace(0,1,51);

plot(axs, uniformxaxis, uniformHead,  '-', 'Color', cUniform,  'LineWidth', 1.3);
plot(axs, uniformxaxis, uniformTorso, '-.', 'Color', cUniform, 'LineWidth', 1.3);
plot(axs, uniformxaxis, uniformArm,   ':', 'Color', cUniform,   'LineWidth', 1.3);

hMulti   = plot(axs, NaN, NaN, '-', 'Color', cMulti, 'LineWidth', 1.5);
hUniform = plot(axs, NaN, NaN, '-', 'Color', cUniform, 'LineWidth', 1.5);

xlabel(axs, 'r / R', 'FontSize', 14);
ylabel(axs, 'Temperature (^{\circ}C)', 'FontSize', 14);
ylim(axs, [37 38]);
xlim(axs, [0, x_tm + 0.10]);

set(axs,'FontName', 'Arial', 'FontSize', 14, ...
    'Box', 'on', 'TickDir', 'in', 'LineWidth', 0.8);

xline(axs, 1.0, ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 0.9);

% In-plot legend: line styles identify segments; blue and yellow identify models.
lgB = legend(axs, [hSeg(:); hMulti; hUniform; hConn], ...
    {seg_names{1}, seg_names{2}, seg_names{3}, ...
     'Multi-layer model', 'Uniform model', 'Connector to boundary'}, ...
    'Orientation','horizontal', 'NumColumns',3, ...
    'Location','northeast', 'Box','on', 'Color',[1 1 1], ...
    'EdgeColor',[0.75 0.75 0.75], 'FontSize',8);
lgB.AutoUpdate = 'off';

drawnow;
figure(hB_num);
print('-djpeg', '-r600', fullfile(out_dir,'FigB_Radial_Head_Torso_Arm.jpg'));

% Plot of legs, feet, and hands
hC = figure('Name','FigC_Radial','Color',[1 1 1],'Visible','on');
hC_num = hC.Number;
apply_pubstyle(hC, 7.5, 4.8);

axs = axes('Parent', hC, 'Position',[0.10 0.12 0.80 0.78]);
hold(axs,'on');
grid(axs,'on');
set(axs,'TickDir','in','Box','on');

hSeg = gobjects(3,1);
segColorsC = repmat(cMulti, 3, 1);
lineStyles = {'-','-.',':'};
nodeHandlesC = gobjects(3,1);

for k = 1:3
    s = k + 3;   % s = 4,5,6

    T_nodes = [r37.T_co(s); r37.T_mu(s); r37.T_fa(s); r37.T_sk(s)];
    rN = R_mid_A(s,:)' ./ R_seg(s);

    r_line = [0; rN; 1.0];
    T_line = [T_nodes(1); T_nodes; T_nodes(4)];

    hSeg(k) = plot(axs, r_line, T_line, ...
        'LineStyle', lineStyles{k}, ...
        'Color', segColorsC(k,:), ...
        'LineWidth', 1.3);

    nodeHandlesC(k) = plot(axs, rN, T_nodes, 'o', ...
        'MarkerSize', 5, ...
        'MarkerFaceColor', segColorsC(k,:), ...
        'MarkerEdgeColor', segColorsC(k,:));

    coreY = [0.02 0.02 -0.02];
    text(axs, rN(1)+0.02, T_nodes(1)+coreY(k), ...
        sprintf('%.2f', T_nodes(1)), ...
        'FontSize', 8);

    skinY = [0.01 0.04 -0.02];
    text(axs, 1.01, T_nodes(end)+skinY(k), ...
        sprintf('%.2f', T_nodes(end)), ...
        'FontSize', 8);

    hConn = plot(axs, [1.0, x_af, x_tm], [T_nodes(4), Taf37, Tmother], ...
        '--', 'Color', cConn, 'LineWidth', 0.9);
end
hAf = plot(axs, x_af, Taf37, 'd', ...
    'Color', cAf, 'MarkerFaceColor', cAf, ...
    'MarkerSize', 6, 'LineStyle', 'none');

% hTm = plot(axs, x_tm, Tmother, 'v', ...
%     'Color', cTm, 'MarkerFaceColor', cTm, ...
%     'MarkerSize', 6, 'LineStyle', 'none');

hTmRef = plot(axs, [0 x_tm+0.06], [Tmother Tmother], ':', ...
    'Color', cTm, 'LineWidth', 0.7);

plot(axs, uniformxaxis, uniformLeg, '-', 'Color', cUniform, 'LineWidth', 1.3);
hMultiC = plot(axs, NaN, NaN, '-', 'Color', cMulti, 'LineWidth', 1.5);
hUniformC = plot(axs, NaN, NaN, '-', 'Color', cUniform, 'LineWidth', 1.5);

xlabel(axs, 'r / R', 'FontSize', 12);
ylabel(axs, 'Temperature (^{\circ}C)', 'FontSize', 12);
ylim(axs, [37 38]);
xlim(axs, [0, x_tm + 0.10]);

set(axs,'FontName', 'Arial', 'FontSize', 12, ...
    'Box', 'on', 'TickDir', 'in', 'LineWidth', 0.8);

% In-plot legend: line styles identify segments; blue and yellow identify models.
lgC = legend(axs, [hSeg(:); hMultiC; hUniformC; hConn], ...
    {seg_names{4}, seg_names{5}, seg_names{6}, ...
     'Multi-layer model', 'Uniform model', 'Connector to boundary'}, ...
    'Orientation','horizontal', 'NumColumns',3, ...
    'Location','northeast', 'Box','on', 'Color',[1 1 1], ...
    'EdgeColor',[0.75 0.75 0.75], 'FontSize',8);
lgC.AutoUpdate = 'off';

xline(axs, 1.0, ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 0.9);
drawnow;

figure(hC_num);
print('-djpeg', '-r600', fullfile(out_dir,'FigC_Radial_Leg_Hand_Foot.jpg'));


%% =========================================================================
%  Umbilical effectivess range
%% =========================================================================
nT = numel(Tmother);
Ec_F_list = 0.1:0.1:0.5;
nEff = numel(Ec_F_list);

Tco_F = zeros(nT, nEff);
Tsk_F = zeros(nT, nEff);
Ta_F  = zeros(nT, nEff);
Taf_F = zeros(nT, nEff);

for j = 1:nEff
    Ec_F = Ec_F_list(j);

    Q_UV_m3s = (90e-6)/60 * 3.2;
    mUA = 0.00556;        % umbilical arterial mass flow (kg/s)=318 mL/min 

    Ep = 0.845;
    Z5 = Ec_F + ((1-Ep)*(1-Ec_F)^2)/(1-Ec_F*(1-Ep));
    Z6 = (Ep*(1-Ec_F))/(1-Ec_F*(1-Ep));

    umb_j = mUA * c_b * Z6;

    for i = 1:nT
        Tm_core = Tmother(i);

        ri = solve_26x26(Tm_core, Nseg, Nlay, Phi, TC_cm, TC_mf, TC_fs, ...
                         h_conv, A_surf, qdot_co, qdot_mu, qdot_fa, qdot_sk, ...
                         V_lay, h_uterus, A_uterus, umb_j);

        Tco_F(i,j) = ri.T_co(1);
        Tsk_F(i,j) = ri.T_sk(1);
        Taf_F(i,j) = ri.Taf;
        Ta_F(i,j)  = ri.Ta;
    end
end

dT_co_F  = Tco_F - Tmother(:);
dT_Ta_F  = Ta_F   - Tmother(:);
dT_Taf_F = Taf_F  - Tmother(:);
dT_Tsk_F = Tsk_F  - Tmother(:);

%% =========================================================================
%  Placental effectivess range
%% =========================================================================
nT = numel(Tmother);
Ep_G_list=0.60:0.1:1; %Placenta heat exchanger effectivness 

nEff_P = numel(Ep_G_list);

Tco_G = zeros(nT, nEff_P);
Tsk_G = zeros(nT, nEff_P);
Ta_G  = zeros(nT, nEff_P);
Taf_G = zeros(nT, nEff_P);


for j = 1:nEff_P
    Ep_G = Ep_G_list(j);
    Ec=0.32;
    Q_UV_m3s = (90e-6)/60* 3.2;
    mUA = 0.00556;        % umbilical arterial mass flow (kg/s)=318 mL/min  
    Z5=Ec+((1-Ep_G)*(1-Ec)^2)/(1-Ec*(1-Ep_G));
    Z6=(Ep_G*(1-Ec))/(1-Ec*(1-Ep_G));
    umb_j = mUA * c_b * Z6;

    for i = 1:nT
        Tm_core = Tmother(i);  

        ri = solve_26x26(Tm_core, Nseg, Nlay, Phi, TC_cm, TC_mf, TC_fs,  h_conv, A_surf, qdot_co, qdot_mu, qdot_fa, qdot_sk,V_lay, h_uterus, A_uterus, umb_j);

        Tco_G(i,j) = ri.T_co(1);
        Tsk_G(i,j) = ri.T_sk(1);   % fetus skin
        Taf_G(i,j) = ri.Taf;
        Ta_G(i,j)  = ri.Ta;
    end
end

dT_co_G  = Tco_G - Tmother(:);
dT_Ta_G  = Ta_G   - Tmother(:);
dT_Taf_G = Taf_G  - Tmother(:);
dT_Tsk_G = Tsk_G  - Tmother(:);

%% =========================================================================
%  FIGURE D — Fetus maternal temperature Difference for varying umbilical
%  cord and placental effectiveness
%% =========================================================================
fig = figure('Name','FigD_Effectiveness','Color',[1 1 1],'Visible','on');
apply_pubstyle(fig, 7.5, 4.8);

% ---- Bottom axis: Umbilical cord effectiveness ----
ax1 = axes('Parent',fig,'Position',[0.12 0.12 0.78 0.78]);
hold(ax1,'on');
grid(ax1,'on');
set(ax1,'TickDir','in','Box','on','FontName','Arial','FontSize',12);

for i = 1:nT
    plot(ax1, Ec_F_list, dT_co_F(i,:),  'k-',  'LineWidth', 1.2);
    plot(ax1, Ec_F_list, dT_Ta_F(i,:),  'k:',  'LineWidth', 1.2);
    plot(ax1, Ec_F_list, dT_Taf_F(i,:), 'k-.', 'LineWidth', 1.2);
    plot(ax1, Ec_F_list, dT_Tsk_F(i,:), 'k--', 'LineWidth', 1.2);
end

ylim(ax1,[0 1]);
xlabel(ax1,'Umbilical Cord Effectiveness','FontSize',12);
ylabel(ax1,'\DeltaT = fetal temperature - maternal temperature (^{\circ}C)','FontSize',12);


% ---- Top axis: Placenta effectiveness ----
ax2 = axes('Parent',fig,'Position',ax1.Position, ...
    'Color','none', ...
    'XAxisLocation','top', ...
    'YAxisLocation','right', ...
    'YColor','none', ...
    'XColor','r',... 
    'TickDir','in', ...
    'Box','off', ...
    'FontName','Arial', ...
    'FontSize',12);

hold(ax2,'on');

for i = 1:nT
    plot(ax2, Ep_G_list, dT_co_G(i,:),  'r-',  'LineWidth', 1.2);
    plot(ax2, Ep_G_list, dT_Ta_G(i,:),  'r:',  'LineWidth', 1.2);
    plot(ax2, Ep_G_list, dT_Taf_G(i,:), 'r-.', 'LineWidth', 1.2);
    plot(ax2, Ep_G_list, dT_Tsk_G(i,:), 'r--', 'LineWidth', 1.2);
end

ylim(ax2,[0 1]);
xlabel(ax2,'Placenta Effectiveness','FontSize',12);
% ---- Dummy handles for line styles ----
hHead = plot(ax1, NaN, NaN, 'k-',  'LineWidth',1.2);
hBlood = plot(ax1, NaN, NaN, 'k:',  'LineWidth',1.2);
hAF = plot(ax1, NaN, NaN, 'k-.', 'LineWidth',1.2);
hSkin = plot(ax1, NaN, NaN, 'k--', 'LineWidth',1.2);

% ---- Dummy handles for parameter type ----
hUmb = plot(ax1, NaN, NaN, 'k-', 'LineWidth',2);
hPlac = plot(ax1, NaN, NaN, 'r-', 'LineWidth',2);
lgd1 = legend(ax1,...
    [hHead hBlood hAF hSkin],...
    {'Center of head','Central blood pool','Amniotic fluid','Fetal skin'},...
    'Location','northwest',...
    'Box','off',...
    'FontSize',11);
lgd2 = legend(ax2,...
    [hUmb hPlac],...
    {'Umbilical cord effectiveness','Placenta effectiveness'},...
    'Location','northeast',...
    'Box','off',...
    'FontSize',11);

linkaxes([ax1 ax2],'y');
uistack(ax2,'top');

%% =========================================================================
%  EXCEL OUTPUT  —  BabyStolwijk_temperatures.xlsx
%  Sheet 1: Single_Point_37C   — all temperatures at T_m = 37 °C
%  Sheet 2: Temperature_Sweep  — full sweep over Fig A range
%  Sheet 3: Checks_and_Balances — heat routing, energy check, CVO
%% =========================================================================

layer_lbl = {'Core','Muscle','Fat','Skin'};
fname_xls = fullfile(out_dir, 'BabyStolwijk_temperatures.xlsx');

% ── Sheet 1: single point (T_m = 37 °C) ──────────────────────────────────
param_names = { ...
    'T_maternal_core_C';     ...
    'T_maternal_axillary_C'; ...   % T_m − 0.27 (Lefrant 2003)
    'T_amniotic_fluid_C';    ...
    'T_fetal_scalp_skin_C';  ...   % T_sk(Head) — closest to Lavesson sensor
    'T_central_blood_C'};

param_vals = [Tmother; Tmother-dT_ax; res.Taf; res.T_sk(1); res.Ta];

for s = 1:Nseg
    for l = 1:Nlay
        param_names{end+1} = sprintf('T_%s_%s_C', layer_lbl{l}, seg_names{s}); %#ok<SAGROW>
        param_vals(end+1)  = res.Temps(4*(s-1)+l);                              %#ok<SAGROW>
    end
end

T_sp = table(param_names, param_vals, param_vals - Tmother, ...
    'VariableNames', {'Parameter','Temperature_C','Delta_from_Tm_C'});
writetable(T_sp, fname_xls, 'Sheet', 'Single_Point_37C');

% ── Sheet 2: temperature sweep (Fig A range) ──────────────────────────────
Taf_sw  = zeros(nA,1);
Tsk_sw  = zeros(nA,1);
Ta_sw   = zeros(nA,1);
Tseg_sw = zeros(nA, Nseg*Nlay);

for i = 1:nA
    ri = solve_26x26(Tm_A_co(i), Nseg, Nlay, Phi, TC_cm, TC_mf, TC_fs, ...
        h_conv, A_surf, qdot_co, qdot_mu, qdot_fa, qdot_sk, ...
        V_lay, h_uterus, A_uterus, umb);
    Taf_sw(i) = ri.Taf;  Tsk_sw(i) = ri.T_sk(1);  Ta_sw(i) = ri.Ta;
    for s = 1:Nseg
        Tseg_sw(i,(s-1)*Nlay+1) = ri.T_co(s);
        Tseg_sw(i,(s-1)*Nlay+2) = ri.T_mu(s);
        Tseg_sw(i,(s-1)*Nlay+3) = ri.T_fa(s);
        Tseg_sw(i,(s-1)*Nlay+4) = ri.T_sk(s);
    end
end

sw_hdr = {'T_maternal_core_C','T_maternal_axillary_C', ...
    'T_amniotic_fluid_C','T_fetal_scalp_skin_C','T_central_blood_C'};
for s = 1:Nseg
    for l = 1:Nlay
        sw_hdr{end+1} = sprintf('T_%s_%s_C', layer_lbl{l}, seg_names{s}); %#ok<SAGROW>
    end
end
T_sw = array2table([Tm_A_co', Tm_A_ax', Taf_sw, Tsk_sw, Ta_sw, Tseg_sw], ...
    'VariableNames', sw_hdr);
writetable(T_sw, fname_xls, 'Sheet', 'Temperature_Sweep');

% ── Sheet 3: Checks & Balances ────────────────────────────────────────────
dT_scalp_core_sw = Tsk_sw - Tm_A_co';
dT_scalp_ax_sw   = Tsk_sw - Tm_A_ax';
dT_af_core_sw    = Taf_sw - Tm_A_co';
dT_af_ax_sw      = Taf_sw - Tm_A_ax';

Q_wall_sw  = h_uterus * A_uterus * dT_af_core_sw;
Q_plac_sw  = umb * (Ta_sw - Tm_A_co');
Q_check_sw = Q_wall_sw + Q_plac_sw;
Q_wall_pct = Q_wall_sw / Q_total * 100;
Q_plac_pct = Q_plac_sw / Q_total * 100;

Q_UV_mLmin_val  = Q_UV_m3s * 1e6 * 60;
Q_CVO_mLmin_val = 1544;
umb_pct_val     = Q_UV_mLmin_val / Q_CVO_mLmin_val * 100;

cb3_hdr = {'T_maternal_core_C','T_maternal_axillary_C', ...
    'T_amniotic_fluid_C','T_fetal_scalp_skin_C','T_central_blood_C', ...
    'dT_scalp_minus_Tcore_C','dT_scalp_minus_Taxillary_C', ...
    'dT_Taf_minus_Tcore_C','dT_Taf_minus_Taxillary_C', ...
    'Q_BMR_total_W','Q_skin_AF_UW_W','Q_placenta_W','Q_check_sum_W', ...
    'Q_skin_AF_UW_pct','Q_placenta_pct', ...
    'Q_UV_mLmin','Q_CVO_estimate_mLmin','Umbilical_pct_of_CVO'};

data_cb3 = [Tm_A_co', Tm_A_ax', Taf_sw, Tsk_sw, Ta_sw, ...
    dT_scalp_core_sw, dT_scalp_ax_sw, dT_af_core_sw, dT_af_ax_sw, ...
    repmat(Q_total,nA,1), Q_wall_sw, Q_plac_sw, Q_check_sw, ...
    Q_wall_pct, Q_plac_pct, ...
    repmat(Q_UV_mLmin_val,nA,1), repmat(Q_CVO_mLmin_val,nA,1), ...
    repmat(umb_pct_val,nA,1)];

T_cb3 = array2table(data_cb3, 'VariableNames', cb3_hdr);
writetable(T_cb3, fname_xls, 'Sheet', 'Checks_and_Balances');

fprintf('Excel saved → %s\n', fname_xls);
fprintf('  Sheet 1: single point at T_m = 37 °C  (%d rows)\n', height(T_sp));
fprintf('  Sheet 2: sweep T_m = %.1f–%.1f °C  (%d rows)\n', Tm_A_co(1), Tm_A_co(end), nA);

[~, idx37] = min(abs(Tm_A_co - 37.0));   % nearest to 37 °C (avoids float equality)
fprintf('\n--- Checks & Balances (T_m = 37 °C) ---\n');
fprintf('  Q_BMR total            = %.4f W\n', Q_total);
fprintf('  Q via skin/AF/UW       = %.4f W  (%.1f%%)\n', Q_wall_sw(idx37), Q_wall_pct(idx37));
fprintf('  Q via placenta         = %.4f W  (%.1f%%)\n', Q_plac_sw(idx37), Q_plac_pct(idx37));
fprintf('  Energy check (sum)     = %.4f W  (error = %.2e W)\n', ...
    Q_check_sw(idx37), Q_check_sw(idx37) - Q_total);
fprintf('  Q_UV                   = %.1f mL/min\n', Q_UV_mLmin_val);
fprintf('  Q_CVO estimate         = %.1f mL/min\n', Q_CVO_mLmin_val);
fprintf('  Umbilical / CVO        = %.1f%%\n', umb_pct_val);
fprintf('  dT scalp − T_core      = %.4f °C\n', Tsk_sw(idx37) - 37.0);
fprintf('  dT scalp − T_axillary  = %.4f °C\n', Tsk_sw(idx37) - (37.0 - dT_ax));
fprintf('  dT T_af − T_core       = %.4f °C\n', Taf_sw(idx37) - 37.0);
fprintf('  dT T_af − T_axillary   = %.4f °C\n', Taf_sw(idx37) - (37.0 - dT_ax));


%% =========================================================================
%  LOCAL FUNCTIONS  (must appear after all script statements — MATLAB R2016b+)
%% =========================================================================

function out = solve_26x26(Tmother, ...
        Nseg, Nlay, Phi, TC_cm, TC_mf, TC_fs, ...
        h_conv, A_surf, qdot_co, qdot_mu, qdot_fa, qdot_sk, ...
        V_lay, h_uterus, A_uterus, umb)
    %SOLVE_26X26  Assemble and solve the 26×26 steady-state fetal system.
    %
    %  Unknowns x(1..24): x(4i-3)=T_co, x(4i-2)=T_mu, x(4i-1)=T_fa, x(4i)=T_sk
    %                     x(25) = T_a  (central arterial blood pool)
    %                     x(26) = T_af (amniotic fluid)
    %
    %  Node energy balance (each layer, each segment):
    %    qdot·V  +  TC_in·(T_in − T)  −  TC_out·(T − T_out)
    %            +  Φ·(T_a − T)  [+  h·A·(T_af − T_sk) for skin only]  = 0
    %
    %  T_a node:  Σ_layers Φ·T_layer − (Σ Φ + umb)·T_a = −umb·T_m
    %  T_af node: Σ_segs h·A·T_sk  − (Σ h·A + h_u·A_u)·T_af = −h_u·A_u·T_m

    N    = Nseg*Nlay + 2;   % 26
    iTA  = N - 1;            % 25  T_a
    iTAF = N;                % 26  T_af

    A_mat = zeros(N, N);
    b_vec = zeros(N, 1);

    for i = 1:Nseg
        ci = 4*(i-1)+1;  mi = 4*(i-1)+2;
        fi = 4*(i-1)+3;  si = 4*(i-1)+4;

        % ── Core ──────────────────────────────────────────────────────────
        A_mat(ci,ci)  = -(TC_cm(i) + Phi(i,1));
        A_mat(ci,mi)  =   TC_cm(i);
        A_mat(ci,iTA) =   Phi(i,1);
        b_vec(ci)     = - qdot_co(i)*V_lay(i,1);

        % ── Muscle ────────────────────────────────────────────────────────
        A_mat(mi,ci)  =   TC_cm(i);
        A_mat(mi,mi)  = -(TC_cm(i) + TC_mf(i) + Phi(i,2));
        A_mat(mi,fi)  =   TC_mf(i);
        A_mat(mi,iTA) =   Phi(i,2);
        b_vec(mi)     = - qdot_mu(i)*V_lay(i,2);

        % ── Fat ───────────────────────────────────────────────────────────
        A_mat(fi,mi)  =   TC_mf(i);
        A_mat(fi,fi)  = -(TC_mf(i) + TC_fs(i) + Phi(i,3));
        A_mat(fi,si)  =   TC_fs(i);
        A_mat(fi,iTA) =   Phi(i,3);
        b_vec(fi)     = - qdot_fa(i)*V_lay(i,3);

        % ── Skin ──────────────────────────────────────────────────────────
        A_mat(si,fi)   =   TC_fs(i);
        A_mat(si,si)   = -(TC_fs(i) + h_conv(i)*A_surf(i) + Phi(i,4));
        A_mat(si,iTAF) =   h_conv(i)*A_surf(i);
        A_mat(si,iTA)  =   Phi(i,4);
        b_vec(si)      = - qdot_sk(i)*V_lay(i,4);
    end

    % ── T_a row ───────────────────────────────────────────────────────────
    for i = 1:Nseg
        for l = 1:Nlay
            A_mat(iTA, 4*(i-1)+l) = A_mat(iTA, 4*(i-1)+l) - Phi(i,l);
        end
    end
    A_mat(iTA,iTA) = sum(Phi(:)) + umb;
    b_vec(iTA)     = umb * Tmother;

    % ── T_af row ──────────────────────────────────────────────────────────
    for i = 1:Nseg
        A_mat(iTAF, 4*i) = h_conv(i)*A_surf(i);
    end
    A_mat(iTAF,iTAF) = -(sum(h_conv.*A_surf) + h_uterus*A_uterus);
    b_vec(iTAF)      = -h_uterus*A_uterus*Tmother;

    % ── Solve ─────────────────────────────────────────────────────────────
    Temps = A_mat \ b_vec;

    out.Ta    = Temps(iTA);
    out.Taf   = Temps(iTAF);
    out.T_co  = Temps(1:4:4*Nseg-3);
    out.T_mu  = Temps(2:4:4*Nseg-2);
    out.T_fa  = Temps(3:4:4*Nseg-1);
    out.T_sk  = Temps(4:4:4*Nseg);
    out.Temps = Temps;
end


function apply_pubstyle(hFig, width_in, height_in)
    %APPLY_PUBSTYLE  Publication format + explicit white/black colours.
    %  Forces white backgrounds and black text/lines on every axes and text
    %  object, defeating MATLAB dark-theme overrides that survive groot resets.
    if nargin < 2, width_in  = 3.5; end
    if nargin < 3, height_in = 2.0; end

    % ── Figure ────────────────────────────────────────────────────────────
    set(hFig, 'Color', [1 1 1]);   % white figure window background
    set(hFig, 'Units',             'inches', ...
              'Position',          [1 1 width_in height_in], ...
              'PaperUnits',        'inches', ...
              'PaperPosition',     [0 0 width_in height_in], ...
              'PaperSize',         [width_in height_in], ...
              'PaperPositionMode', 'manual', ...
              'Renderer',          'painters');

    % ── Axes ──────────────────────────────────────────────────────────────
    ax = findall(hFig, 'type', 'axes');
    for k = 1:numel(ax)
        ax(k).Color           = [1 1 1];           % axes plot area: white
        ax(k).XColor          = [0 0 0];           % x spine, ticks, labels
        ax(k).YColor          = [0 0 0];           % y spine, ticks, labels
        ax(k).ZColor          = [0 0 0];
        ax(k).GridColor       = [0.85 0.85 0.85];
        ax(k).MinorGridColor  = [0.92 0.92 0.92];
        ax(k).FontName        = 'Arial';
        ax(k).FontSize        = 9;
        ax(k).LineWidth       = 1;
        ax(k).Box             = 'on';
        ax(k).TickDir         = 'out';
        % Force tick label and title colours (dark theme sets these independently)
        ax(k).XLabel.Color    = [0 0 0];
        ax(k).YLabel.Color    = [0 0 0];
        ax(k).Title.Color     = [0 0 0];
        try ax(k).LooseInset = ax(k).TightInset; end
    end

    % ── All text objects (titles, annotations, colorbars) ─────────────────
    txt = findall(hFig, 'type', 'text');
    for k = 1:numel(txt)
        txt(k).Color    = [0 0 0];
        txt(k).FontName = 'Arial';
    end

    % ── Legends ───────────────────────────────────────────────────────────
    lg = findall(hFig, 'type', 'legend');
    for k = 1:numel(lg)
        lg(k).FontName  = 'Arial';
        lg(k).FontSize  = 9;
        lg(k).Box       = 'off';
        lg(k).Color     = [1 1 1];   % white legend background
        lg(k).TextColor = [0 0 0];   % black legend text
    end
end