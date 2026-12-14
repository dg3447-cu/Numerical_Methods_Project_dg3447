% Main file for my numerical methods project - dg3447.

% Goal 1: inject a DC current at node 1 of an N-node resistive chain
% and solve for the resulting node voltages.

% Goal 2: compare how quickly the voltages are recovered with
% Cholesky factorization vs. LU decomposition.

clear all; clc;

% NOTE: For some reason when I allow my matlab to run on multiple cores,
% the timing measurements on Cholesky and LU get screwed up, and as a 
% result the Cholesky curve sometimes dips above LU randomly. Limiting
% MATLAB to 1 thread fixes this because you just queue all the timing
% measurements in series.
maxNumCompThreads(1);

% ------- Simulation setup -------
N_list = 10:10:1000; % number of nodes in the R ladder
current_source = 1; % Amps

% Storage for R and LU times
t_chol = zeros(size(N_list));
t_LU = zeros(size(N_list));
V_err = zeros(size(N_list));

for i = 1:length(N_list)
    N = N_list(i);

    % Find the L+G matrix for the chain of N nodes
    
    B_circuit = zeros(N, N - 1); % works b/c N-1 resistors are not ground-connected
    for e = 1:N - 1
        B_circuit(e, e) = 1;
        B_circuit(e + 1, e) = -1;
    end
    R_circuit = eye(N - 1); % b/c all resistors are 1 ohm, R = I_(N-1)
    L_circuit = B_circuit * inv(R_circuit) * B_circuit';
    G_circuit = zeros(N); G_circuit(N, N) = 1; % last resistor = shunt
    LpG_circuit = L_circuit + G_circuit;

    % ------- Analysis -------

    % Apply cholesky
    R = custom_chol(LpG_circuit);
    V_cholesky = solve_node_voltages_cholesky(R, current_source);

    % Apply LU
    [L, U] = lu(LpG_circuit);
    V_LU = solve_node_voltages_LU(L, U, current_source);

    % ------- Look at timing -------
    t_chol(i) = timeit(@() chol(LpG_circuit)); % tracks 1 output, R
    t_LU(i) = timeit(@() lu(LpG_circuit), 2); % tracks 2 outputs, L and U
    V_err(i) = sum(abs(V_cholesky - V_LU));
end

% ------- Plot runtime vs. N -------
figure;
loglog(N_list, t_chol);
hold on
loglog(N_list, t_LU);
hold off
grid on;
xlabel('Number of nodes');
ylabel('Runtime (s)');
legend('Cholesky', 'LU');

% ------- Plot the error between cholesky and LU vs. N -------
figure;
plot(N_list, V_err)
grid on;
xlabel('Number of nodes');
ylabel('L1 error between Cholesky and LU');

% ------- Plot the ratio between the runtimes -------
figure;
plot(N_list, t_LU ./ t_chol)
grid on;
xlabel('Number of nodes');
ylabel('Ratio of LU to Cholesky Runtime');

% -----------------------------------------------------------------------
% Dan's function library
% -----------------------------------------------------------------------

% My implementation of cholesky factorization
function R = custom_chol(A)
    n = size(A, 1);
    R = zeros(n);

    % Compute R manually
    for j = 1:n
        for i = 1:j - 1
            R(i, j) = (A(i, j) - R(1: i - 1, i)' * R(1:i - 1, j)) / R(i, i);
        end
        R(j, j) = sqrt(A(j, j) - R(1:j - 1, j)' * R(1:j - 1, j));
    end

    % Compare R with the one recovered from MATLAB's "chol" function
    R_hat = chol(A);
    e = sum(abs(R - R_hat), 'all');

    % NOTE: I commented this out because it's always pretty much zero.
    % Uncomment if you want to see the L1 error get printed.
    % disp("Error between my implementation and MATLAB's: "); disp(e);
end

% A solver that computes V from the system (L + G) * V = I_0 * e_1
% using the result of Cholesky factorization.
function V = solve_node_voltages_cholesky(R, I_0)
    n = size(R, 1);
    I = zeros(n, 1); I(1) = I_0;

    % Apply forward substitution
    z = zeros(n, 1);
    for i = 1:n
        z(i) = (I(i) - R(1:i - 1, i)' * z(1:i - 1)) / R(i, i);
    end

    % Apply back substitution
    V = zeros(n, 1);
    for i = n:-1:1
        V(i) = (z(i) - R(i, i + 1:n) * V(i + 1:n)) / R(i, i);
    end
end

% Same thing as the other solve_node_voltages function, but
% re-implemented following algorithm 2 in the report
function V = solve_node_voltages_LU(L, U, I_0)
    n = size(U, 1);
    I = zeros(n, 1); I(1) = I_0;

    % Apply forward substitution
    z = zeros(n, 1);
    for i = 1:n
        z(i) = (I(i) - L(i, 1:i - 1) * z(1:i - 1)) / L(i, i);
    end

    % Apply back substitution
    V = zeros(n, 1);
    for i = n:-1:1
        V(i) = (z(i) - U(i, i + 1:n) * V(i + 1:n)) / U(i, i);
    end
end
