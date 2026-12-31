%% 4.8 kW solar PV grid-connected system with MPPT
% Boost converter + three-phase inverter + L filter + 415 V, 50 Hz grid
% Parts 1-2 use average-value converters. Part 3 simulates PWM switching.
clear; clc; close all
vis = 'on'; if exist('OCTAVE_VERSION', 'builtin'), vis = 'off'; end

%% Part 1: PV module (single-diode model), array = 10 series x 2 parallel
Voc0 = 37.3; Isc0 = 8.66; Kv = -0.123; Ki = 0.0052;
Ns = 60; n = 1.2; Rsm = 0.25; Rp = 300; Nser = 10; Npar = 2;
Gc = [200 400 600 800 1000 1000 1000];  Tc = [25 25 25 25 25 50 75];
Vm = linspace(0, 42, 4201);                     % module voltage grid
Ipv_tab = zeros(numel(Gc), numel(Vm));  Pmpp = zeros(1, numel(Gc));
for c = 1:numel(Gc)
  a    = n*Ns*1.380649e-23*(Tc(c)+273.15)/1.602176634e-19;
  Voc  = Voc0 + Kv*(Tc(c)-25);
  Iscr = Isc0 + Ki*(Tc(c)-25);                  % Isc at 1000 W/m2
  I0   = (Iscr - Voc/Rp)/(exp(Voc/a) - 1);
  Iph  = Iscr*(Rp+Rsm)/Rp*Gc(c)/1000;
  I = Iph*ones(size(Vm));
  for it = 1:80                                 % Newton-Raphson
    e  = exp((Vm + I*Rsm)/a);
    f  = Iph - I0*(e-1) - (Vm + I*Rsm)/Rp - I;
    df = -I0*Rsm/a*e - Rsm/Rp - 1;
    I  = I - f./df;
  end
  I = max(I, 0);
  Ipv_tab(c,:) = Npar*I;
  Pmpp(c) = max(Nser*Vm .* Ipv_tab(c,:));
end
Va = Nser*Vm;  dVa = Va(2) - Va(1);
fprintf('Array maximum power at 1000 W/m2, 25 C: %.0f W\n', Pmpp(5));

f1 = figure('visible', vis, 'position', [0 0 900 600]);
try, theme(f1, 'light'); catch, end
subplot(2,2,1); plot(Va, Ipv_tab(1:5,:)); grid on; axis([0 420 0 20])
xlabel('V'); ylabel('A'); title('I-V: 200 to 1000 W/m^2')
subplot(2,2,2); plot(Va, Va.*Ipv_tab(1:5,:)); grid on; axis([0 420 0 5500])
xlabel('V'); ylabel('W'); title('P-V: 200 to 1000 W/m^2')
subplot(2,2,3); plot(Va, Ipv_tab(5:7,:)); grid on; axis([0 420 0 20])
xlabel('V'); ylabel('A'); title('I-V: 25, 50, 75 C')
subplot(2,2,4); plot(Va, Va.*Ipv_tab(5:7,:)); grid on; axis([0 420 0 5500])
xlabel('V'); ylabel('W'); title('P-V: 25, 50, 75 C')
print(f1, 'pv_curves.png', '-dpng', '-r100')

%% Converter design values
fsw = 10e3;
L = 5e-3; rL = 0.1; Cpv = 100e-6; Cdc = 1000e-6;    % boost and DC link
Lf = 8e-3; Rf = 0.1;                                 % grid filter
Vdcref = 700;  Vg = 415*sqrt(2/3);  w0 = 2*pi*50;    % grid phase peak

%% Controller gains
wc = 2*pi*500;  Kpi = Lf*wc;  Kii = Kpi*200;         % inverter current
wv = 2*pi*20;   kdc = 1.5*Vg/(Vdcref*Cdc);
Kpv = wv/kdc;   Kiv = Kpv*wv/4;                      % DC link voltage
wn = 2*pi*20;   Kpp = 2*0.707*wn;  Kip = wn^2;       % PLL

%% Part 2: full system, run with two MPPT methods
dt = 20e-6; tend = 2; N = round(tend/dt); Tm = 0.02; nm = round(Tm/dt);
dd = 0.005; dec = 20; M = N/dec;
methods = {'Perturb and Observe', 'Incremental Conductance'};

for run = 1:2
  vpv = Va(find(Ipv_tab(5,:) > 0, 1, 'last'));  iL = 0;  vdc = Vdcref;
  d = 0.5;  id = 0;  iq = 0;  xv = 0;  xd = 0;  xq = 0;
  th = 0;  thg = 0;  xp = 0;
  Vold = vpv; Iold = 0; Pold = 0; dirn = -1;
  Epv = 0; Eg = 0; Eloss = 0; Eseg = zeros(1,3); Emax = zeros(1,3);
  W0 = 0.5*Cpv*vpv^2 + 0.5*Cdc*vdc^2;
  lg = zeros(M, 10);

  for k = 1:N
    t = (k-1)*dt;
    if t < 0.6, c = 5; s = 1; G = 1000;
    elseif t < 1.2, c = 2; s = 2; G = 400;
    else, c = 4; s = 3; G = 800; end

    % PV array current from lookup table
    x = min(max(vpv/dVa, 0), numel(Va)-1.001);  j = floor(x) + 1;  fr = x - j + 1;
    ipv = Ipv_tab(c,j)*(1-fr) + Ipv_tab(c,j+1)*fr;

    % MPPT: adjust boost duty cycle every 20 ms
    if mod(k, nm) == 0
      P = vpv*ipv;
      if run == 1                        % perturb and observe (d changes voltage)
        if P < Pold, dirn = -dirn; end
        d = d + dirn*dd;  Pold = P;
      else                               % incremental conductance
        dV = vpv - Vold;  dI = ipv - Iold;
        if abs(dV) < 0.05
          if dI > 0.05, d = d - dd; elseif dI < -0.05, d = d + dd; end
        else
          g = dI/dV + ipv/max(vpv,1);
          if g > 0.003, d = d - dd; elseif g < -0.003, d = d + dd; end
        end
        Vold = vpv;  Iold = ipv;
      end
      d = min(max(d, 0.2), 0.8);
    end

    % Grid: angle jumps by 15 degrees at t = 1.6 s
    gang = thg;  if t >= 1.6, gang = thg + 15*pi/180; end
    vgd = Vg*cos(gang - th);  vgq = Vg*sin(gang - th);

    % Phase-locked loop drives vgq to zero
    ep = vgq/Vg;  w = w0 + Kpp*ep + Kip*xp;  xp = xp + ep*dt;

    % DC link voltage loop sets active current
    ev = vdc - Vdcref;  idr = Kpv*ev + Kiv*xv;
    if abs(idr) < 15, xv = xv + ev*dt; end
    idr = min(max(idr, -15), 15);

    % Current loops (unity power factor, iq* = 0)
    edi = idr - id;  eqi = -iq;
    ud = Kpi*edi + Kii*xd + vgd - w*Lf*iq;
    uq = Kpi*eqi + Kii*xq + vgq + w*Lf*id;
    um = hypot(ud, uq);  ulim = vdc/sqrt(3);
    if um > ulim, ud = ud*ulim/um;  uq = uq*ulim/um;
    else, xd = xd + edi*dt;  xq = xq + eqi*dt; end

    Pg = 1.5*(vgd*id + vgq*iq);
    Epv = Epv + vpv*ipv*dt;  Eg = Eg + Pg*dt;
    Eloss = Eloss + (rL*iL^2 + 1.5*Rf*(id^2 + iq^2))*dt;
    Eseg(s) = Eseg(s) + vpv*ipv*dt;  Emax(s) = Emax(s) + Pmpp(c)*dt;

    if mod(k-1, dec) == 0
      m = (k-1)/dec + 1;
      werr = atan2(sin(gang - th), cos(gang - th))*180/pi;
      lg(m,:) = [t, G, vpv*ipv, Pmpp(c), vpv, d, vdc, Pg, id, werr];
    end

    % Power circuit equations
    idc  = 1.5*(ud*id + uq*iq)/vdc;
    dvpv = (ipv - iL)/Cpv;
    diL  = (vpv - (1-d)*vdc - rL*iL)/L;
    dvdc = ((1-d)*iL - idc)/Cdc;
    did  = (ud - Rf*id - vgd + w*Lf*iq)/Lf;
    diq  = (uq - Rf*iq - vgq - w*Lf*id)/Lf;
    iL  = max(iL + diL*dt, 0);                % update iL first (stable)
    vpv = vpv + (ipv - iL)/Cpv*dt;
    vdc = vdc + dvdc*dt;  id = id + did*dt;  iq = iq + diq*dt;
    th  = th + w*dt;  thg = thg + w0*dt;
  end

  W1 = 0.5*Cpv*vpv^2 + 0.5*L*iL^2 + 0.5*Cdc*vdc^2 + 0.75*Lf*(id^2 + iq^2);
  R(run).lg = lg;
  fprintf('\n--- %s ---\n', methods{run});
  fprintf('MPPT efficiency at 1000 / 400 / 800 W/m2: %.2f / %.2f / %.2f %%\n', 100*Eseg./Emax);
  fprintf('Overall MPPT efficiency : %.2f %%\n', 100*sum(Eseg)/sum(Emax));
  for q = [0.45 0.6; 1.05 1.2; 1.85 2.0]'
    jj = lg(:,1) >= q(1) & lg(:,1) < q(2);
    fprintf('Steady efficiency %.2f-%.2f s  : %.2f %%\n', q(1), q(2), 100*sum(lg(jj,3))/sum(lg(jj,4)));
  end
  fprintf('DC link voltage range   : %.0f to %.0f V\n', min(lg(:,7)), max(lg(:,7)));
  fprintf('Energy: PV %.0f J, grid %.0f J, losses %.0f J\n', Epv, Eg, Eloss);
  fprintf('Energy balance error    : %.2f %%\n', 100*abs(Epv - Eg - Eloss - (W1-W0))/Epv);
  j1 = lg(:,1) > 0.45 & lg(:,1) < 0.6;
  fprintf('Grid power at 1000 W/m2 : %.0f W\n', mean(lg(j1,8)));
  after = find(lg(:,1) >= 1.6 & abs(lg(:,10)) > 1, 1, 'last');
  fprintf('PLL settles within 1 degree in %.0f ms\n', 1000*(lg(after,1) - 1.6));
end

a1 = R(1).lg;  a2 = R(2).lg;  x = a1(:,1);
f2 = figure('visible', vis, 'position', [0 0 900 1100]);
try, theme(f2, 'light'); catch, end
subplot(5,1,1); plot(x, a1(:,4), 'k--', x, a1(:,3), 'b', x, a2(:,3), 'r')
ylabel('W'); title('PV power: maximum (dashed), P&O (blue), IncCond (red)'); ylim([0 5500])
subplot(5,1,2); plot(x, a1(:,5), x, a2(:,5)); ylabel('V'); title('PV voltage')
subplot(5,1,3); plot(x, a1(:,7)); ylabel('V'); title('DC link voltage (reference 700 V)')
subplot(5,1,4); plot(x, a1(:,8)); ylabel('W'); title('Power sent to grid')
subplot(5,1,5); plot(x, a1(:,10)); ylabel('deg'); title('PLL angle error (grid jumps 15 deg at 1.6 s)')
xlabel('Time (s)')
print(f2, 'pv_results.png', '-dpng', '-r100')

%% Part 3: switching simulation of the inverter for current distortion
h = 0.5e-6;  t = (0:round(0.1/h)-1)*h;           % 5 grid cycles
Ipk = mean(a1(a1(:,1) > 0.45 & a1(:,1) < 0.6, 9));
ud = Vg + Rf*Ipk;  uq = w0*Lf*Ipk;
ph = [0; -2*pi/3; 2*pi/3];
vref = ud*cos(w0*t + ph) - uq*sin(w0*t + ph);
vref = vref - (max(vref) + min(vref))/2;         % zero-sequence injection
tri = 4*abs(mod(t*fsw, 1) - 0.5) - 1;            % triangular carrier
leg = 350*sign(vref/350 - tri);
vph = leg(1,:) - mean(leg);                      % phase a voltage, 3-wire
e = Vg*cos(w0*t);
al = 1 - Rf*h/Lf;  i0 = Ipk;
ia = [i0, filter(h/Lf, [1 -al], vph(1:end-1) - e(1:end-1), al*i0)];
X = fft(ia)/numel(ia)*2;                         % bins are 10 Hz apart
mag = abs(X(1:floor(numel(ia)/2)));
I1 = mag(6);                                     % 50 Hz bin
rest = mag; rest([1 6]) = 0;
fprintf('\n--- Switching simulation (10 kHz PWM) ---\n');
fprintf('Fundamental current     : %.2f A peak\n', I1);
fprintf('Current THD (all)       : %.2f %%\n', 100*sqrt(sum(rest.^2))/I1);
fprintf('THD up to 50th harmonic : %.2f %%\n', 100*sqrt(sum(mag(11:5:251).^2))/I1);

f3 = figure('visible', vis, 'position', [0 0 900 600]);
try, theme(f3, 'light'); catch, end
subplot(2,1,1); plot(t*1000, ia); xlabel('ms'); ylabel('A'); title('Grid current, phase a')
subplot(2,1,2); fr = (0:numel(mag)-1)*10/1000; plot(fr, 100*mag/I1)
axis([0 45 0 5]); xlabel('kHz'); ylabel('% of 50 Hz'); title('Current spectrum')
print(f3, 'pv_thd.png', '-dpng', '-r100')
