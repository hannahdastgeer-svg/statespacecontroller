%part a

A=[-57.75 -14.42 -15.82 -16.26 -5.5 -7;
-25.3 -43 -12.7 -11 -13.6 -5;
178 88.6 55.6 57.3 30.2 25;
22.9 -10 -0.14 -0.08 0.04 -0.008;
-26 37.5 -3.6 0.15 -0.13 0.033;
-0.83 -8.2 9.25 -0.01 0.04 -0.02];

B=[1.559 -0.8;
-4 3.8;
0.65 -2.4;
0 0;
0 0;
0 0];

C=eye(6);

D=zeros(6,2);

%Check that the system is controllable by examining the rank of the controllability matrix.
controllabilityMatrix = ctrb(A, B);
controllabilityRank = rank(controllabilityMatrix);
isControllable = controllabilityRank == size(A, 1);

lambdaDesired = [-1.5; -1.5; -9; -6; -7.5; -20];
x0 = [1;1;1;1;1;1];

% Compute state-feedback gain for the desired closed-loop poles.
feedbackGain = place(A, B, lambdaDesired);
closedLoopEigenvalues = eig(A - B * feedbackGain);

%Plot the closed-loop system trajectories for all six state space variables and for two control inputs
closedLoopSystem = ss(A - B * feedbackGain, B, C, D);
timeVector = linspace(0, 10, 1000);
[stateTrajectory, ~] = initial(closedLoopSystem, x0, timeVector);
controlTrajectory = -(feedbackGain * stateTrajectory')';
figure;
subplot(2,1,1);
plot(timeVector, stateTrajectory, 'LineWidth', 1.2);
grid on;
xlabel('Time (s)'); ylabel('States');
legend('x_1','x_2','x_3','x_4','x_5','x_6');
subplot(2,1,2);
plot(timeVector, controlTrajectory, 'LineWidth', 1.2);
grid on;
xlabel('Time (s)'); ylabel('Control inputs');
legend('u_1','u_2');

% Display controllability and achieved closed-loop poles.
fprintf('Controllability rank: %d/%d\n', controllabilityRank, size(A, 1));
disp('Closed-loop eigenvalues:');
disp(closedLoopEigenvalues);

%--------------------------------------------------------------------------
%part b 
R1=10*eye(6);
R2=5*eye(2);

%Check that the controllability-observability conditions for the design of the linear-quadratic optimal controller are satisfied.
observabilityMatrix = obsv(A, C);
observabilityRank = rank(observabilityMatrix);
isObservable = observabilityRank == size(A, 1);

%Use lqr to find the optimal feedback gain and the optimal performance
%criterion value
[Fopt, P] = lqr(A, B, R1, R2);
optimalClosedLoopEigenvalues = eig(A - B * Fopt);
Jopt = 0.5*transpose(x0)*P*x0;

%Plot the closed-loop system trajectories for all six state space variables and for two control inputs
lqrClosedLoopSystem = ss(A - B * Fopt, B, C, D);
[lqrStateTrajectory, ~] = initial(lqrClosedLoopSystem, x0, timeVector);
lqrControlTrajectory = -(Fopt * lqrStateTrajectory')';
figure;
subplot(2,1,1);
plot(timeVector, lqrStateTrajectory, 'LineWidth', 1.2);
grid on;
xlabel('Time (s)'); ylabel('States');
legend('x_1','x_2','x_3','x_4','x_5','x_6');
subplot(2,1,2);
plot(timeVector, lqrControlTrajectory, 'LineWidth', 1.2);
grid on;
xlabel('Time (s)'); ylabel('Control inputs');
legend('u_1','u_2');
fprintf('Observability rank: %d/%d\n', observabilityRank, size(A, 1));
disp('LQR closed-loop eigenvalues:');
disp(optimalClosedLoopEigenvalues);
fprintf('Optimal performance criterion: %.6f\n', Jopt);

%--------------------------------------------------------------------------
%part c
C=[1 0 0 0 0 0;
0 1 0 0 0 0];
D=zeros(2,2);

%Check that the system is observable
observabilityMatrix = obsv(A, C);
observabilityRank = rank(observabilityMatrix);
isObservable = observabilityRank == size(A, 1);

%Place the closed-loop system eigenvalues via the eigenvalue assignment technique using the MATLAB function place as in Part a.
%Place the observer closed-loop eigenvalues in the desired location such that the observer is roughly 5-6 times faster than the system
observerPoles = 5 * real(optimalClosedLoopEigenvalues);
observerGain = place(A', C', observerPoles)';
observerClosedLoopEigenvalues = eig(A - observerGain * C);

% case 1- observer initial conditions are arbitrarily chosen subject
xhat0 = [1;2;3;4;5;6];

%Plot the difference between the actual output signal and the observed (estimated) output signal
observerSystem = ss(A - observerGain * C, zeros(6,2), C, zeros(2,2));
[estimatedOutput, ~] = initial(observerSystem, xhat0, timeVector);
actualOutput = C * stateTrajectory';
outputError = actualOutput' - estimatedOutput;
figure;
plot(timeVector, outputError, 'LineWidth', 1.2);
grid on;
xlabel('Time (s)'); ylabel('Output estimation error');
legend('y_1-\hat{y}_1','y_2-\hat{y}_2');
%Plot the observed state space variables
[estimatedStateTrajectory, ~] = initial(ss(A - observerGain * C, zeros(6,2), eye(6), zeros(6,2)), xhat0, timeVector);
figure;
plot(timeVector, estimatedStateTrajectory, 'LineWidth', 1.2);
grid on;
xlabel('Time (s)'); ylabel('Estimated states');
legend('x̂_1','x̂_2','x̂_3','x̂_4','x̂_5','x̂_6');

% case 2- observer initial conditions are obtained via the least square formula
%xhat=pinv(C'*C)*C'*y0 with y0=C*x0
y0 = C * x0;
xhat0LeastSquares = pinv(C' * C) * C' * y0;
[estimatedStateLeastSquares, ~] = initial(ss(A - observerGain * C, zeros(6,2), eye(6), zeros(6,2)), xhat0LeastSquares, timeVector);
estimatedOutputLeastSquares = (C * estimatedStateLeastSquares')';
%Plot the difference between the actual output signal and the observed (estimated) output signal
outputErrorLeastSquares = (C * stateTrajectory')' - estimatedOutputLeastSquares;
figure;
plot(timeVector, outputErrorLeastSquares, 'LineWidth', 1.2);
grid on;
xlabel('Time (s)'); ylabel('Output estimation error');
legend('y_1-\hat{y}_1','y_2-\hat{y}_2');
%Plot the observed state space variables
figure;
plot(timeVector, estimatedStateLeastSquares, 'LineWidth', 1.2);
grid on;
xlabel('Time (s)'); ylabel('Estimated states');
legend('x̂_1','x̂_2','x̂_3','x̂_4','x̂_5','x̂_6');
