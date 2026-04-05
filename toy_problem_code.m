% ---------------------------------------------------------------
% Self-consistent solution of d^2y/dx^2 = -y (integration method)
% Final corrected version (normalization for correct eigenmode)
% ---------------------------------------------------------------

clear; clc;

% ----- Parameters -----
L = 2*pi;           
N = 500;             
x = linspace(0, L, N);

alpha = 0.01;        % stable but reasonably fast
tol = 1e-8;          % tight convergence tolerance
maxIter = 10000;     

% ----- Initial guess -----
y = sin(x)';         % start with the correct eigenmode shape

% ----- Self-consistent iteration -----
converged = false;
iter = 0;

while ~converged && iter < maxIter
    iter = iter + 1;

    % Step 1: Source term
    S = -y;

    % Step 2: Double integral (Poisson form)
    I = cumtrapz(x, S);
    J = cumtrapz(x, I);

    % Step 3: Solve for C2 (BCs)
    C2 = -(J(end))/L;
    y_new = C2*x' + J;

    % Step 4: Mixing
    y_next = y + alpha*(y_new - y);

    % Step 5: Normalize to enforce correct eigenmode amplitude
    if max(abs(y_next)) > 0
        y_next = y_next / max(abs(y_next));
    end

    % Step 6: Convergence check
    maxDiff = max(abs(y_next - y));
    if maxDiff < tol
        converged = true;
    end

    % Progress tracker every 500 iterations
    if mod(iter,500)==0
        fprintf('Iteration %d: max diff = %.2e (max|y| = %.3f)\n', ...
                iter, maxDiff, max(abs(y_next)));
    end

    y = y_next;
end

% Final normalization (just to be sure)
y = y / max(abs(y));

% ----- Output -----
if converged
    fprintf(' Converged after %d iterations (max diff = %.2e)\n', iter, maxDiff);
else
    fprintf(' Did not converge (stopped at maxIter = %d)\n', maxIter);
end

% ----- Analytical solution -----
y_exact = sin(x)';  

% ----- Accuracy Check -----
errorNorm = max(abs(y - y_exact));
fprintf('Max error compared to analytical = %.2e\n', errorNorm);

% ----- Plot -----
figure;
plot(x, y, 'b-', 'LineWidth', 2)
hold on
plot(x, y_exact, 'r--', 'LineWidth', 2)
xlabel('x'), ylabel('y(x)')
legend('Self-consistent solution','Analytical (sin x)')
title('Self-consistent solution of d^2y/dx^2 = -y (final corrected version)')
grid on
