%2-DoF robot tracking
clear;
close all;
global link1 link2
link1 = 0.8;
link2 = 0.5;

%for i=1:3
q=[pi/6;3*pi/5];
rrr=0.2;
T=12;
tau=0.0001;
h=100;
gamma=300;
t=0:tau:T;
iter=length(t)-1;
theta(:,1)=q;
dtheta(:,1)=q-q;

Y0 = inv(Jacob(theta(:,1)));
x0 = dtheta(:,1);

[Ppx,Ppy]=position(theta(:,1));
initx=Ppx(end);
inity=Ppy(end);
E=zeros(2,2,iter);
H=zeros(2,2,iter);
G=zeros(2,2,iter);
GE=zeros(2,2,iter);
G1=zeros(2,2,iter);
DX=zeros(2,2,iter);

%欧拉模型
%**************************************************************************
A(:,:,1)=Jacob(theta(:,1));
X(:,:,1)=inv(A(:,:,1));
thetaEuler(:,1) = theta(:,1);
dthetaEuler(:,1) = dtheta(:,1);
rdx(1)=rrr*cos(pi*t(1)/4)+initx-rrr*cos(pi*0/4);
rdy(1)=rrr*sin(pi*t(1)/10)+inity-rrr*sin(pi*0/10);

drdx(1)=-rrr*sin(pi*t(1)/4)*pi/4;
drdy(1)=rrr*cos(pi*t(1)/10)*pi/10;

ddrdx(1)=-rrr*cos(pi*t(1)/4)*(pi/4)^2;
ddrdy(1)=-rrr*sin(pi*t(1)/10)*(pi/10)^2;

rd(:,1)=[rdx(1);rdy(1)];%%%r
drd(:,1)=[drdx(1);drdy(1)];%%%dr
ddrd(:,1)=[ddrdx(1);ddrdy(1)];%%%dr

[Ppx,Ppy]=position(theta(:,1));
ra(:,1)=[Ppx(end);Ppy(end)];

for k=1:iter-1
    k

%     %Heart curve
 rdx(k+1)=rrr*sin(pi*t(k+1)/4)*sin(pi*t(k+1)/4)*sin(pi*t(k+1)/4)+initx;
 rdy(k+1)=rrr*(13*cos(pi*t(k+1)/4)-5*cos(2*pi*t(k+1)/4)-2*cos(3*pi*t(k+1)/4)-cos(4*pi*t(k+1)/4))/16+inity-rrr*(13*cos(pi*0/4)-5*cos(2*pi*0/4)-2*cos(3*pi*0/4)-cos(4*pi*0/4))/16;
% 
 drdx(k+1)=rrr*3*pi*sin(pi*t(k+1)/4)*sin(pi*t(k+1)/4)*cos(pi*t(k+1)/4)/4;
 drdy(k+1)=rrr*pi*(-13*sin(pi*t(k+1)/4)+5*2*sin(2*pi*t(k+1)/4)+2*3*sin(3*pi*t(k+1)/4)+4*sin(4*pi*t(k+1)/4))/64;


rd(:,k+1)=[rdx(k+1);rdy(k+1)];%%%r
drd(:,k+1)=[drdx(k+1);drdy(k+1)];%%%dr

    A(:,:,k)=Jacob(theta(:,k));
    dA(:,:,k)=dJacob(theta(:,k),dtheta(:,k));
    theta(:,k+1)=theta(:,k)+tau*dtheta(:,k);
    thetaEuler(:,k+1) = theta(:,k+1);
    [Ppx,Ppy]=position(theta(:,k+1));
    ra(:,k+1)=[Ppx(end);Ppy(end)];
    b(:,k+1)=drd(:,k+1)-gamma*(ra(:,k+1)-rd(:,k+1));
    E(:,:,k)=A(:,:,k)*X(:,:,k)*A(:,:,k)-A(:,:,k);
    H(:,:,k)=dA(:,:,k)*X(:,:,k)*A(:,:,k)+A(:,:,k)*X(:,:,k)*dA(:,:,k)-dA(:,:,k);
    GE(:,:,k)=A(:,:,k)'*E(:,:,k)*A(:,:,k)';
    DX(:,:,k)=-GE(:,:,k)*(h*(norm(E(:,:,k),"fro"))^2+trace(E(:,:,k)'*H(:,:,k)))/(norm(GE(:,:,k),"fro"))^2;
    X(:,:,k+1)=X(:,:,k)+tau*DX(:,:,k);
    dtheta(:,k+1)=X(:,:,k+1)*b(:,k+1);
    dthetaEuler(:,k+1) = dtheta(:,k+1);
    e1E(k) = norm(E(:,:,k),"fro");
end

for i=1:iter
    [posix(:,i),posiy(:,i)]=position(theta(:,i));
    thexy(:,i)=rd(:,i);
    errorx(i)=abs(posix(3,i)-thexy(1,i));
    errory(i)=abs(posiy(3,i)-thexy(2,i));
    error(i)=norm([posix(3,i);posiy(3,i)]-thexy(:,i));
end

figure(8);
semilogy(t(1:iter-1),e1E);

figure(7);
plot(t(1:iter),dtheta);

figure(6);
plot(t(1:iter-1),e1E);

figure(5);
plot(t(1:iter),theta);

figure(1);

for i=1:floor(iter/200):iter/10
    plot([posix(1,i),posix(2,i)],[posiy(1,i),posiy(2,i)],'m','LineWidth',1.5);hold on;
    plot([posix(2,i),posix(3,i)],[posiy(2,i),posiy(3,i)],'c','LineWidth',1.5);hold on;
end
for i=floor(iter/10):floor(iter/40):iter
    plot([posix(1,i),posix(2,i)],[posiy(1,i),posiy(2,i)],'m','LineWidth',1.5);hold on;
    plot([posix(2,i),posix(3,i)],[posiy(2,i),posiy(3,i)],'c','LineWidth',1.5);hold on;
end
plot(posix(3,:),posiy(3,:),'b','LineWidth',4);hold on;
plot(thexy(1,:),thexy(2,:),'-.r','LineWidth',2);

figure(2);

plot(posix(3,:),posiy(3,:),'b','LineWidth',4);hold on;
plot(thexy(1,:),thexy(2,:),'-.r','LineWidth',2);

figure(3);
semilogy(t(1:iter),errorx(1:iter),'--b',t(1:iter),errory(1:iter),'r');

figure(4);
semilogy(t(1:iter),error(1:iter));hold on;