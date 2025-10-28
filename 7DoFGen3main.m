%% LCZNN-Based Position Tracking for Kinova Gen3
clear; clc; close all;

dt   = 0.001;           
T    = 8;               
t    = 0:dt:T;          
N    = length(t);
beta = 8;               
Kp   = 500 * eye(3);   

theta0  = [4.96057056026583;0.660658960310472;2.75114314406386;4.44260916406301;4.82097937383267;1.79775384436865;2.26894427287528];
dtheta0 = zeros(7,1);                         
x(:,1)=kinova_gen3_fkine(theta0);
r     = 0.18;                
s     = t / T;               

% Position (x, y, z)
xd = [ x(1,1) + r * sin(pi*s).^2 .* cos(3*pi*s);       % x: 扭曲波动
       x(2,1) + r * sin(pi*s).^2 .* sin(4*pi*s);       % y: 扭曲波动
       x(3,1) + r * sin(pi*s).^2 .* cos(2*pi*s)];      % z: 扭曲波动

% Velocity (derivative)
xd_dot = zeros(3,N);
xd_dot(1,:) = r * 2*pi/T .* sin(pi*s).*cos(pi*s) .* cos(3*pi*s) ...
              - r * 3*pi/T .* sin(pi*s).^2 .* sin(3*pi*s);
xd_dot(2,:) = r * 2*pi/T .* sin(pi*s).*cos(pi*s) .* sin(4*pi*s) ...
              + r * 4*pi/T .* sin(pi*s).^2 .* cos(4*pi*s);
xd_dot(3,:) = r * 2*pi/T .* sin(pi*s).*cos(pi*s) .* cos(2*pi*s) ...
              - r * 2*pi/T .* sin(pi*s).^2 .* sin(2*pi*s);

theta  = zeros(7,N);  theta(:,1)  = theta0;
dtheta = zeros(7,N);  dtheta(:,1) = dtheta0;
x      = zeros(3,N);
e      = zeros(3,N);
Xrec   = cell(1,N);

[J0, dJ0] = Jdjacob(theta0, dtheta0);  
A = J0(1:3,:);      
X = pinv(A);          
Xrec{1} = X;

for k = 1:N-1
    
    x(:,k) = kinova_gen3_fkine(theta(:,k));  
    x(:,k) = x(1:3,k);
    e(:,k) = xd(:,k) - x(:,k);
    [J, dJ] = Jdjacob(theta(:,k), dtheta(:,k));
    A = J(1:3,:);       
    dA = dJ(1:3,:);
    E = A * X * A - A;
    H = dA * X * A + A * X * dA - dA;
    num = -A' * E * A';
    den = norm(A' * E * A', 'fro')^2 + eps;
    Xdot = num / den * (beta/2 * norm(E, 'fro')^2 + trace(E' * H)); %LCZNN
    X = X + dt * Xdot;
    Xrec{k+1} = X;
    dtheta(:,k+1) = X * (xd_dot(:,k) + Kp * e(:,k));
    theta(:,k+1) = theta(:,k) + dt * dtheta(:,k+1);
end

% Final Forward Kinematics
x(:,N) = kinova_gen3_fkine(theta(:,N));
x(:,N) = x(1:3,N);


figure;
plot3(xd(1,:), xd(2,:), xd(3,:), 'r--', 'LineWidth', 2); hold on;
plot3(x(1,:), x(2,:), x(3,:), 'b-', 'LineWidth', 2);
xlabel('X (m)','Interpreter','latex'); 
ylabel('y (m)','Interpreter','latex'); 
zlabel('z (m)','Interpreter','latex');
legend('Desired path', 'Tracked trajectory');

figure;
plot(t, theta);
xlabel('$t$ (s)','Interpreter','latex'); 
ylabel('(rad)','Interpreter','latex');

figure;
plot(t, dtheta);
xlabel('$t$ (s)','Interpreter','latex'); 
ylabel('(rad/s)','Interpreter','latex');

figure;
plot(t, e(1,:),t, e(2,:),t, e(3,:));
xlabel('$t$ (s)','Interpreter','latex'); 
ylabel('(m)','Interpreter','latex');

figure;
plot(t, vecnorm(e));
xlabel('$t$ (s)','Interpreter','latex'); 
ylabel('(m)','Interpreter','latex');

num = N;  
posix = zeros(8,num);  
posiy = zeros(8,num);  
posiz = zeros(8,num);  

for k = 1:N
    [posix(:,k),posiy(:,k),posiz(:,k)] = kinova_gen3_fkine1(theta(:,k));
end

figure; hold on;
xlabel('X (m)', 'Interpreter','latex'); 
ylabel('Y (m)', 'Interpreter','latex'); 
zlabel('Z (m)', 'Interpreter','latex');
view(3); 

for i = 1:floor(num/200):floor(num/10)
    plot3([posix(1,i),posix(2,i)],[posiy(1,i),posiy(2,i)],[posiz(1,i),posiz(2,i)],'r','LineWidth',1);
    plot3([posix(2,i),posix(3,i)],[posiy(2,i),posiy(3,i)],[posiz(2,i),posiz(3,i)],'c','LineWidth',1);
    plot3([posix(3,i),posix(4,i)],[posiy(3,i),posiy(4,i)],[posiz(3,i),posiz(4,i)],'r','LineWidth',1);
    plot3([posix(4,i),posix(5,i)],[posiy(4,i),posiy(5,i)],[posiz(4,i),posiz(5,i)],'b','LineWidth',1);
    plot3([posix(5,i),posix(6,i)],[posiy(5,i),posiy(6,i)],[posiz(5,i),posiz(6,i)],'r','LineWidth',1);
    plot3([posix(6,i),posix(7,i)],[posiy(6,i),posiy(7,i)],[posiz(6,i),posiz(7,i)],'c','LineWidth',1);
    plot3([posix(7,i),posix(8,i)],[posiy(7,i),posiy(8,i)],[posiz(7,i),posiz(8,i)],'r','LineWidth',0.5);
end

for i = floor(num/10):floor(num/60):num
    plot3([posix(1,i),posix(2,i)],[posiy(1,i),posiy(2,i)],[posiz(1,i),posiz(2,i)],'r','LineWidth',1);
    plot3([posix(2,i),posix(3,i)],[posiy(2,i),posiy(3,i)],[posiz(2,i),posiz(3,i)],'c','LineWidth',1);
    plot3([posix(3,i),posix(4,i)],[posiy(3,i),posiy(4,i)],[posiz(3,i),posiz(4,i)],'r','LineWidth',1);
    plot3([posix(4,i),posix(5,i)],[posiy(4,i),posiy(5,i)],[posiz(4,i),posiz(5,i)],'b','LineWidth',1);
    plot3([posix(5,i),posix(6,i)],[posiy(5,i),posiy(6,i)],[posiz(5,i),posiz(6,i)],'r','LineWidth',1);
    plot3([posix(6,i),posix(7,i)],[posiy(6,i),posiy(7,i)],[posiz(6,i),posiz(7,i)],'c','LineWidth',1);
    plot3([posix(7,i),posix(8,i)],[posiy(7,i),posiy(8,i)],[posiz(7,i),posiz(8,i)],'r','LineWidth',0.5);
end

plot3(posix(8,:), posiy(8,:), posiz(8,:),'-b','LineWidth',4);  
plot3(xd(1,:), xd(2,:), xd(3,:),'-.r','LineWidth',2);           



