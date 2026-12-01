clc; clear; close all;

% Given Matrices
M = [2 0 0; 0 2 0; 0 0 2]; % Mass matrix (kg)
C = [0.5 0 0; 0 0.5 0; 0 0 0.5]; % Damping matrix (Ns/m)
K = [200 -100 0; -100 200 -100; 0 -100 100]; % Stiffness matrix (N/m)

% Compute eigenvalues of the generalized eigenvalue problem
[eigenvectors, eigenvalues] = eig(K, M);

% Extract and sort natural frequencies (rad/s)
omega_n = sqrt(diag(eigenvalues));
omega_n = sort(omega_n, 'ascend');

% Maximum natural frequency
omega_max = omega_n(end);

% Display critical time step (for stability of central difference)
dt_crit = 2 / omega_max;
fprintf('Max natural frequency: %.4f rad/s\n', omega_max);
fprintf('Critical time step: %.6f s\n', dt_crit);

% Time parameters
dt = 0.001; % Time step
T = 50; % Total time
num_steps = T / dt;

% Newmark-beta parameters (constant acceleration method)
beta = 1/4; gamma = 1/2;

% Initial conditions
U = zeros(3, num_steps); % Displacement
V = zeros(3, num_steps); % Velocity
A = zeros(3, num_steps); % Acceleration
F = zeros(3, num_steps); % External force

% Time-stepping loop
for n = 1:num_steps-1
    t = n * dt;
    F(:,n+1) = [0; 10*sin(2*t); 0]; % Force at node 2
    
    % Compute effective stiffness matrix
    K_eff = M / (beta * dt^2) + gamma * C / (beta * dt) + K;
    
    % Compute effective force vector
    F_eff = F(:,n+1) + M * (U(:,n) / (beta * dt^2) + V(:,n) / (beta * dt) + A(:,n) * (1/(2*beta) - 1)) + ...
            C * (U(:,n) * gamma / (beta * dt) - V(:,n) * (gamma / beta - 1) - A(:,n) * dt * (gamma / (2*beta) - 1));
    
    % Solve for displacement
    U(:,n+1) = K_eff \ F_eff;
    
    % Solve for velocity and acceleration
    A(:,n+1) = (U(:,n+1) - U(:,n)) / (beta * dt^2) - V(:,n) / (beta * dt) - A(:,n) * (1/(2*beta) - 1);
    V(:,n+1) = V(:,n) + dt * ((1 - gamma) * A(:,n) + gamma * A(:,n+1));
end

% Plot results
t = 0:dt:T-dt;
plot(t, U(2, :), 'r', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('Displacement at Node 2 (m)');
% title('Implicit Dynamic Analysis (Newmark-beta)');
grid on;

hold on

%% This part is for the explicit dynamics. As the matrices are the same, those are not rewritten.

% Time parameters
%dt = 0.01; % Time step
%T = 1; % Total time
%num_steps = T / dt;

% Initial conditions
U = zeros(3, num_steps); % Displacement
V = zeros(3, num_steps); % Velocity
F = zeros(3, num_steps); % External force

% Compute inverse of mass matrix for efficiency
%M_inv = inv(M);

% Initial acceleration
A = M \ (F(:,1) - C * V(:,1) - K * U(:,1));

% Time-stepping loop (Central Difference)
for n = 2:num_steps-1
    t = n * dt;
    F(:,n) = [0; 10*sin(2*t); 0]; % Force at node 2
    
    % Compute next displacement using central difference
    U(:,n+1) = (2 * U(:,n) - U(:,n-1) + dt^2 * (M \ (F(:,n) - C * V(:,n) - K * U(:,n))));
    
    % Compute velocity
    V(:,n) = (U(:,n+1) - U(:,n-1)) / (2 * dt);
end

% Plot results
t = 0:dt:T-dt;
plot(t, U(2, :), 'b', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('Displacement at Node 2 (m)');
grid on;
hold on

%% This part is for the Explicit Solution using Houboult Method

% Initialization
U = zeros(3, num_steps);
V = zeros(3, num_steps);
A = zeros(3, num_steps);
F = zeros(3, num_steps);

% Initial acceleration
A(:,1) = M \ (F(:,1) - C*V(:,1) - K*U(:,1));

% Artificial previous steps (needed for Houbolt)
U(:,2) = U(:,1) + dt*V(:,1) + 0.5*dt^2*A(:,1);
U(:,3) = U(:,2) + dt*V(:,1) + 0.5*dt^2*A(:,1); % Rough estimate

a1 = 11/(6*dt^2);
a2 = 3/(dt);
a3 = 2;
a4 = 1/3;

K_eff = a1*M + a2*C + K;

for n = 3:num_steps-1
    t = n * dt;
    F(:,n) = [0; 10*sin(2*t); 0];
    
    RHS = F(:,n) + M * (3*U(:,n) - 1.5*U(:,n-1) + (1/3)*U(:,n-2)) / dt^2 ...
               + C * (3*U(:,n) - 4*U(:,n-1) + U(:,n-2)) / dt;

    U(:,n+1) = K_eff \ RHS;
    V(:,n+1) = (U(:,n+1) - U(:,n)) / dt;
    A(:,n+1) = (V(:,n+1) - V(:,n)) / dt;
end

% Plot results
t = 0:dt:T-dt;
plot(t, U(2, :), 'b', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('Displacement at Node 2 (m)');
% After plotting the explicit solution
legend('Imp. Soln. (Newmark-Beta)', 'Exp. Soln (Central Difference).', 'Exp. Soln (Houbolt Method)')
% title('Explicit Dynamic Analysis (Central Difference)');
grid on;
