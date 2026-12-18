function out = UniformModelFunction(Tmother)
%Author: Konrad Rykaczewski, konradr@asu.edu 

% Code implementing Guenkawa and Ferreira, Steady-state Temperature
% Distribution in a Fetus, Proceedings of 15th Intenratinoal Conference on
% Heat Transfer, Fluid Mechanics, and thermodynamics, pg.2039 to 2044, 2021

% Usage: out = UniformModelFunction(Tmother)
%returns 
% Returns fetal center temperature (segment 1 center) and outputs.

%% ---------- Physical constants &  ----------
rho_b = 1050;        % kg/m3
c_b   = 3617;        % J/kgK

mUA = 0.00556;        % umbilical arterial mass flow (kg/s)=318 mL/min or 
mUV = 0.00556;        % umbilical venous mass flow (kg/s)

Ec=0.32;%umbilical cord counterflow heat exchanger effectivness 

Ep=0.845; %placenta effectivness
Z5=Ec+((1-Ep)*(1-Ec)^2)/(1-Ec*(1-Ep));
Z6=(Ep*(1-Ec))/(1-Ec*(1-Ep));

h_uterus = 22;           % W/m2K uterine conv
A_uterus = 0.15;         % m2 uterine inner area

%% ---------------- Guenkawa table updated with more realistic physiological parameters(6 segments) ----------------
% Columns: [R (m), L (m), k (W/mK), omega (1/s), qdot (W/m3), h (W/m2K)]
%Rows: head,torso,arm,arm,leg,leg]
seg = [
    0.0534,  0.061, 0.53, 0.010, 8474.2, 224;
    0.054,  0.190, 0.43, 0.005,  1700.9, 222.8;
    0.016,  0.147, 0.37, 0.0065, 551.6, 427;
    0.016,  0.147, 0.37, 0.0065, 661.6, 427;
    0.021,  0.203, 0.38, 0.0082, 562.6, 369;
    0.021,  0.203, 0.38, 0.0082, 562.6, 369
];
R = seg(:,1); Lseg = seg(:,2); k = seg(:,3);
omega = seg(:,4); qdot = seg(:,5); h = seg(:,6);

% Derived geometric quantities (exact formulae)
A_surf = 2*pi .* R .* Lseg;            % segment surface area

%% ------- Bessel-based closed-form segment coefficients -------
c_i = sqrt(omega.* rho_b* c_b./k);
z = c_i .* R;
I0 = besseli(0,z);
I1 = besseli(1,z);

Z1i=1-(h.*I0)./(c_i.*k.*I1+h.*I0);
Z2i=qdot.*Z1i./(omega*rho_b*c_b);


%amniotic fluid energy balance coefficients aW11*Ta+aW12*Taf=-aC1
aW11=sum(h.*A_surf.*(1-(h.*I0)./(c_i.*k.*I1+h.*I0)));
aW12=-sum(h.*A_surf.*(1-(h.*I0)./(c_i.*k.*I1+h.*I0)))-h_uterus*A_uterus;
aC1=sum(h.*A_surf.*qdot.*(1-(h.*I0)./(c_i.*k.*I1+h.*I0))./(omega*rho_b*c_b))+h_uterus*A_uterus*Tmother;

%blood reservoir energy balance coefficients: aW21*Ta+aW22*Taf=-aC2
aW21=sum(2*3.141.*h.*R.*Lseg.*(1-(h.*I0)./(c_i.*k.*I1+h.*I0)))+mUA*c_b-mUV*c_b*Z5;
aW22=-sum(2*3.141.*h.*R.*Lseg.*(1-(h.*I0)./(c_i.*k.*I1+h.*I0)));
aC2=sum(3.141.*qdot.*R.*R.*Lseg.*(2*h./(R.*omega*rho_b*c_b).*(1-(h.*I0)./(c_i.*k.*I1+h.*I0))-1))-mUA*c_b*Z6*Tmother;

%directly solved
Taf=(aC1*aW21/aW11-aC2)/(aW22-aW21*aW12/aW11);
Ta=(-Taf*aW12-aC1)/aW11;

%head center segment (segment 1) center temp closed form
i = 1;
c1 = sqrt(omega(i) * rho_b * c_b / k(i));
z1 = c1 * R(i);
I0_1 = besseli(0,z1); I1_1 = besseli(1,z1);
D1 = k(i) * c1 * I1_1 + h(i) * I0_1;
T_part1 = qdot(i) / ( omega(i) * rho_b * c_b );
Cpref1 = - h(i) / D1;
T_center = (Ta + T_part1) + Cpref1 * ((Ta + T_part1) - Taf);
T_fetus = T_center;
Tshead=Ta*Z1i(i)+Taf*(1-Z1i(i))+Z2i(i);
Z1i=1-(h.*I0)./(c_i.*k.*I1+h.*I0);
Z2i=qdot.*Z1i./(omega*rho_b*c_b);

%output head center, blood pool, amniotic fluid, scalp (skin on the head) temperatures 
out=[T_fetus, Ta, Taf, Tshead];

%instead of above output, here we output the radial variation of
%radial temperature variation in Radius/50 steps in head, torso, arm, and
%leg columns
% ivals=1:51;
% out=zeros(length(ivals),4);
% cols=[1 2 3 5];
% for j=1:length(ivals)
%     for ki=1:4
%         i = cols(ki); % actual loop value (1,2,3,5)
%         c1 = sqrt(omega(i) * rho_b * c_b/k(i));
%         z1 = c1 * R(i);
%         I0_1 = besseli(0,z1); I1_1 = besseli(1,z1);
%         I0_r=besseli(0,c1*R(i)*(j-1)/50);
%         D1 = k(i) * c1 * I1_1 + h(i) * I0_1;
%         T_part1 = qdot(i) / ( omega(i) * rho_b * c_b );
%         Cpref1 = - h(i)*I0_r / D1;
%         T_r= (Ta + T_part1) + Cpref1 * ((Ta + T_part1) - Taf);
%         out(j,ki)=T_r;% store in column 1–4
%     end
% end
% end

