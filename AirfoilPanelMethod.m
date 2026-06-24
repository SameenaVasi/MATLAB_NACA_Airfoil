clear; clc; close all;

%% STEP 1: NACA AIRFOIL GEOMETRY
%  NACA Parameters
NACA   = '2412';          % NACA designation as a string
N      = 100;             % Num of panels
alpha_deg = 5;            % Angle of attack (deg)
Vinf   = 1.0;             % Freestream velocity (normalised to 1)

% Parse NACA digits
m = str2double(NACA(1)) / 100;   % Max camber as fraction of chord
p = str2double(NACA(2)) / 10;    % Chordwise location of max camber
t = str2double(NACA(3:4)) / 100; % Max thickness as fraction of chord

% Cosine clustering (more points near leading/trailing edge)
x    = (1 - cos(beta)) / 2;   % x from 0 (leading edge) to 1 (trailing edge)

% Thickness distribution (NACA formula)
yt = (t/0.2) .* (0.2969*sqrt(x) - 0.1260*x - 0.3516*x.^2 + 0.2843*x.^3 - 0.1015*x.^4);

% camber line and its slope
yc    = zeros(size(x));
dyc   = zeros(size(x));

for i = 1:length(x)
    if x(i) < p
        yc(i)  = (m/p^2) * (2*p*x(i) - x(i)^2);
        dyc(i) = (2*m/p^2) * (p - x(i));
    else
        yc(i)  = (m/(1-p)^2) * ((1-2*p) + 2*p*x(i) - x(i)^2);
        dyc(i) = (2*m/(1-p)^2) * (p - x(i));
    end
end

theta = atan(dyc);   %local slope angle of the camber line

xu = x  - yt .* sin(theta);   
yu = yc + yt .* cos(theta);   
xl = x  + yt .* sin(theta);   
yl = yc - yt .* cos(theta);   

X = [xu(end:-1:1), xl(2:end)];
Y = [yu(end:-1:1), yl(2:end)];

%plot the airfoil
figure('Name','Step 1: Airfoil Geometry','Color','white');
fill(X, Y, [0.6 0.8 1.0], 'EdgeColor', 'k', 'LineWidth', 1.5);
hold on;
plot(x, yc, 'r--', 'LineWidth', 1.5);          % Camber line
plot([0 1], [0 0], 'k:', 'LineWidth', 1);       % Chord line
axis equal; grid on;
xlabel('x/c  (chordwise position)');
ylabel('y/c  (thickness)');
title(['NACA ' NACA ' Airfoil Geometry']);
legend('Airfoil surface', 'Camber line', 'Chord line', 'Location','northeast');

%% STEP 2: DISCRETIZE INTO PANELS
%  replace the smooth airfoil surface with N flat panels.

Np = length(X) - 1;   % Number of panels

% Pre-allocate panel properties
xm    = zeros(1, Np);   % Control point x (midpoint)
ym    = zeros(1, Np);   % Control point y (midpoint)
S     = zeros(1, Np);   % Panel length
phi   = zeros(1, Np);   % Panel angle (radians)

for i = 1:Np
    xm(i)  = (X(i) + X(i+1)) / 2;
    ym(i)  = (Y(i) + Y(i+1)) / 2;
    dx     = X(i+1) - X(i);
    dy     = Y(i+1) - Y(i);
    S(i)   = sqrt(dx^2 + dy^2);
    phi(i) = atan2(dy, dx);
end

%Visualise the panels and control points
figure('Name','Step 2: Panel Discretisation','Color','white');
plot(X, Y, 'k-o', 'MarkerSize', 3, 'LineWidth', 1); hold on;
plot(xm, ym, 'r.', 'MarkerSize', 10);

% Draw normals
for i = 1:5:Np
    nx = -sin(phi(i));   % Outward normal x-component
    ny =  cos(phi(i));   % Outward normal y-component
    quiver(xm(i), ym(i), nx*0.03, ny*0.03, 0, 'b', 'LineWidth', 1.2);
end

axis equal; grid on;
xlabel('x/c'); ylabel('y/c');
title(['Panel Discretisation — ', num2str(Np), ' panels']);
legend('Panel edges', 'Control points', 'Outward normals');

%% STEP 3: BUILD AND SOLVE THE LINEAR SYSTEM
alpha = alpha_deg * pi / 180;   % Convert angle of attack to radians

% influence coefficient matrix A
A = zeros(Np, Np);

for i = 1:Np
    for j = 1:Np
        if i == j
            A(i,j) = pi;
        else
            % Vector from panel j's start to control point i
            dx = xm(i) - X(j);
            dy = ym(i) - Y(j);

            % Panel j geometry
            cphi = cos(phi(j));
            sphi = sin(phi(j));

            % Transform to panel j's local coordinates
            A_loc =  dx*cphi + dy*sphi;
            B_loc = -dx*sphi + dy*cphi;
            C_loc = S(j);

            % Analytical integral of source influence (from potential flow)
            D_loc = (A_loc - C_loc)^2 + B_loc^2;
            E_loc = A_loc^2 + B_loc^2;

            % Avoid log(0) if points coincide (shouldn't happen with good panelling)
            if E_loc < 1e-10 || D_loc < 1e-10
                continue;
            end

            % Normal velocity influence (the key formula from potential theory)
            A(i,j) = ( (B_loc * log(D_loc/E_loc)/2) ...
                      + (A_loc - C_loc) * atan2(B_loc, A_loc - C_loc) ...
                      - A_loc * atan2(B_loc, A_loc) ) * ...
                      cos(phi(i) - phi(j)) ...
                    + ( ((A_loc - C_loc)*log(D_loc/E_loc)/2 - A_loc*log(E_loc)/2 + C_loc) ...
                      + B_loc*(atan2(B_loc, A_loc - C_loc) - atan2(B_loc, A_loc)) ) * ...
                      sin(phi(i) - phi(j));
        end
    end
end

b = -Vinf * (cos(alpha) * (-sin(phi)) + sin(alpha) * cos(phi));
lambda = A \ b';

%% STEP 4: COMPUTE SURFACE VELOCITY AND PRESSURE COEFFICIENT
%  Cp < 0 → suction
%  Cp > 0 → compression
%  Cp = 1 → stagnation point

Vt = zeros(1, Np);   % Tangential velocity at each control point

for i = 1:Np
    %freestream tangential component
    Vt(i) = Vinf * (cos(alpha)*cos(phi(i)) + sin(alpha)*sin(phi(i)));

    % Add contribution from every panel's source
    for j = 1:Np
        if i == j
            % Self-influence on tangential velocity is zero by symmetry
            continue;
        end

        dx = xm(i) - X(j);
        dy = ym(i) - Y(j);

        cphi = cos(phi(j));
        sphi = sin(phi(j));

        A_loc =  dx*cphi + dy*sphi;
        B_loc = -dx*sphi + dy*cphi;
        C_loc = S(j);

        D_loc = (A_loc - C_loc)^2 + B_loc^2;
        E_loc = A_loc^2 + B_loc^2;

        if E_loc < 1e-10 || D_loc < 1e-10
            continue;
        end

        % Tangential influence coefficient (companion to the normal one above)
        Vt(i) = Vt(i) + (lambda(j) / (4*pi)) * ...
            ( -sin(phi(i) - phi(j)) * log(D_loc/E_loc) ...
              + 2*cos(phi(i) - phi(j)) * ...
                (atan2(B_loc, A_loc - C_loc) - atan2(B_loc, A_loc)) );
    end
end

%Pressure coefficient via Bernoulli
Cp = 1 - (Vt / Vinf).^2;

% Plot Cp distribution
% upper surface Cp is plotted as negative
% The enclosed area between upper and lower curves = lift

figure('Name','Step 4: Pressure Coefficient','Color','white');
plot(xm, Cp, 'b.-', 'MarkerSize', 8, 'LineWidth', 1.2); hold on;
yline(0, 'k--');
set(gca, 'YDir', 'reverse');   % Invert y-axis (aerodynamic convention)
grid on;
xlabel('x/c  (chordwise position)');
ylabel('C_p  (pressure coefficient)');
title(['Pressure Distribution — NACA ' NACA ', \alpha = ' num2str(alpha_deg) '°']);
legend('C_p distribution');

% Annotate stagnation point
[~, stag_idx] = max(Cp);
plot(xm(stag_idx), Cp(stag_idx), 'ro', 'MarkerSize', 10, 'LineWidth', 2);
text(xm(stag_idx)+0.02, Cp(stag_idx), 'Stagnation point', 'FontSize', 9);

%% STEP 5: COMPUTE LIFT COEFFICIENT
%  integrating the pressure difference between the upper and lower surfaces. In coefficient form:
% Integrate Cp around the airfoil to get normal force coefficient
Cn = -sum(Cp .* sin(phi) .* S);   % Normal force coefficient (perpendicular to chord)
Ca = -sum(Cp .* cos(phi) .* S);   % Axial force coefficient  (along chord)

% Resolve into lift (perpendicular to freestream) and drag (along freestream)
Cl_panel = Cn * cos(alpha) - Ca * sin(alpha);
Cd_panel = Cn * sin(alpha) + Ca * cos(alpha);   % Pressure drag (should be ~0 in potential flow)

% Thin airfoil theory prediction
Cl_theory = 2 * pi * sin(alpha);

fprintf('  NACA %s  |  Alpha = %.1f deg\n', NACA, alpha_deg);
fprintf('========================================\n');
fprintf('  Cl (Panel Method)    = %.4f\n', Cl_panel);
fprintf('  Cl (Thin Airfoil)    = %.4f\n', Cl_theory);
fprintf('  Cd (Pressure Drag)   = %.4f  (should be ~0)\n', Cd_panel);

%% STEP 6: Cl vs ANGLE OF ATTACK SWEEP

alpha_range = linspace(-10, 15, 30) * pi/180;
Cl_sweep    = zeros(size(alpha_range));
Cl_theory_sweep = 2 * pi * sin(alpha_range);

for k = 1:length(alpha_range)
    al = alpha_range(k);

    % Right-hand side for this angle of attack
    b_k = -Vinf * (cos(al) * (-sin(phi)) + sin(al) * cos(phi));
    lam_k = A \ b_k';

    % Tangential velocities
    Vt_k = zeros(1, Np);
    for i = 1:Np
        Vt_k(i) = Vinf * (cos(al)*cos(phi(i)) + sin(al)*sin(phi(i)));
        for j = 1:Np
            if i == j; continue; end
            dx = xm(i) - X(j); dy = ym(i) - Y(j);
            cphi = cos(phi(j)); sphi = sin(phi(j));
            A_loc =  dx*cphi + dy*sphi;
            B_loc = -dx*sphi + dy*cphi;
            C_loc = S(j);
            D_loc = (A_loc - C_loc)^2 + B_loc^2;
            E_loc = A_loc^2 + B_loc^2;
            if E_loc < 1e-10 || D_loc < 1e-10; continue; end
            Vt_k(i) = Vt_k(i) + (lam_k(j)/(4*pi)) * ...
                (-sin(phi(i)-phi(j))*log(D_loc/E_loc) ...
                 + 2*cos(phi(i)-phi(j))*(atan2(B_loc, A_loc-C_loc) - atan2(B_loc, A_loc)));
        end
    end

    Cp_k = 1 - (Vt_k/Vinf).^2;
    Cn_k = -sum(Cp_k .* sin(phi) .* S);
    Ca_k = -sum(Cp_k .* cos(phi) .* S);
    Cl_sweep(k) = Cn_k * cos(al) - Ca_k * sin(al);
end

figure('Name','Step 6: Cl vs Alpha','Color','white');
plot(alpha_range*180/pi, Cl_sweep, 'b.-', 'MarkerSize', 10, 'LineWidth', 1.5); hold on;
plot(alpha_range*180/pi, Cl_theory_sweep, 'r--', 'LineWidth', 1.5);
xline(0, 'k:'); yline(0, 'k:');
grid on;
xlabel('\alpha  (angle of attack, degrees)');
ylabel('C_l  (lift coefficient)');
title(['Lift Curve — NACA ' NACA]);
legend('Panel Method', 'Thin Airfoil Theory  (2\pi sin\alpha)', 'Location','northwest');