function HADS( )
% double direction derivative-free method for
% monotone equations with convex constraints

%%%%%%%%%%%%%%%%%问题选取及维数设置%%%%%%%%%%%
tic;
problem =23;  % =1,2,3,4,5...10
% n =50000;
n =100000;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%obtain the given initial point whose each component is different
 b=ones(n,1);
for i=1:n
 b(i)=0.5;
%  b(i)=-1/8;
%  b(i)=-0.6;
%  b(i)=(3/4)^1;
%  b(i)=1/i;
end
xk=b;

%%%%%obtain the initial point by random selection 
% xk = rand(n,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%参数初始化%%%%%%%%%%%%%%%
tol=0.00001;% the condition of the method terminated
maxit=1000;% the condition of the method terminated
gammak=1; % Initial acceleration parameter.
lambda=0.2; %Correction parameter
xi=1;%defined in Step 3
zeta=1;%defined in Step 3
iter = 0; %number of iterations
nF = 0; %number of computing function
sigma=0.0001;%defined in line search
%sigma2=0.0001;%defined in line search
rho=0.9;%defined in line search
pi=0.8;%defined in line search
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%算法开始执行%%%%%%%%%%%%%% 

%%%%%%%%%%%%%%%%%调用测试函数%%%%%%%%%%%%%%
if problem==1
    F=@F_P1; %“@+函数名”自编函数的调用格式
    Pc=@Pc_P1;
elseif problem==2
    F=@F_P2;
    Pc=@Pc_P2;
elseif problem==3
    F=@F_P3;
    Pc=@Pc_P3; 
elseif problem==4
    F=@F_P4;
    Pc=@Pc_P4; 
elseif problem==5
    F=@F_P5;
    Pc=@Pc_P5; 
elseif problem==6
    F=@F_P6;
    Pc=@Pc_P6;
elseif problem==7
    F=@F_P7;
    Pc=@Pc_P7;
elseif problem==8
    F=@F_P8;
    Pc=@Pc_P8;
elseif problem==9
    F=@F_P9;
    Pc=@Pc_P9;
elseif problem==10
    F=@F_P10;
    Pc=@Pc_P10;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     Fk=F(xk); 
     nF=nF+1;
     dk=-(lambda+1)*Fk;
%%%%%%%%%%%%%%%%%开始迭代%%%%%%%%%%%%%%%%%
while ( iter < maxit && norm(Fk) >tol  )
       alphak=xi;
       bate=zeta;
       zk=xk+(alphak+bate*gammak)*dk;
       Fzk=F(zk);
       nF=nF+1;
       while(-Fzk'*dk<sigma*(alphak+bate*gammak)*norm(dk)^2  & alphak>10^(-5))
           alphak=alphak*rho;
           bate=bate*pi;
           zk=xk+(alphak+bate*gammak)*dk;
           Fzk=F(zk);
           nF=nF+1;  
       end
       chik= Fzk'*(xk-zk)/norm(Fzk)^2;
        xk1 = xk -chik*Fzk;
        xknew = Pc(xk1);
        Fknew = F(xknew);
        nF=nF+1;
        yk=Fknew-Fk;
        sk=zk-xk;
%        sk=xknew-xk;
% gammaknew=(yk'*yk)/(yk'*sk);
%        gammaknew=(yk'*yk)/((1+lambda)*(alphak+alphak^2)*(yk'*dk));
%         gammaknew=(yk'*dk)/((alphak+alphak^2)*(norm(dk)^2));
      gammaknew=(yk'*yk)*(sk'*sk)/((alphak+bate*gammak)*(yk'*dk))^2;  %The first acceleration parameter
%       gammaknew=(yk'*yk)*(sk'*sk)/(yk'*sk)^2;
%      gammaknew=(sk'*yk)/(sk'*sk); %The second acceleration parameter
    
      %dknew=-gammaknew^(-1)*Fk;
       
      dknew=-(lambda+1)*gammaknew^(-1)*Fknew;

 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%      
      xk=xknew;
      Fk=Fknew; 
      dk=dknew;
      gammak=gammaknew;
      iter=iter+1;
end
toc;
%output file  
   diary dataHADS_eq.m
      fprintf('%5i&%5i& %5i&%.4f&  %.5e\n',n,iter,nF,toc,norm(Fk))        
      diary off
%%%%%%%%%%%%%%%%%%%%%%算法终止%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%---------------Define F(*) and Pc(*)--------------------

%------Problem 1------
function y=F_P1(x)
n=length(x);
y=ones(n,1);
for i=1:n
    y(i)=exp(x(i))-1;
end
% Projection operator
function y=Pc_P1(x)
y=max(x,0);

%------Problem 2------
function y=F_P2(x)
n=length(x);
y=ones(n,1);
h=1/(n+1);
y(1)=x(1)-exp(cos(h*(x(1)+x(2))));
for i=2:(n-1)
    y(i)=x(i)-exp(cos(h*(x(i-1)+x(i)+x(i+1))));
end    
y(n)=x(n)-exp(cos(h*(x(n-1)+x(n))));
% %Projection operator
function y=Pc_P2(x)
y=max(x,0);

%------Problem 3------
function y=F_P3(x)
n=length(x);
y=ones(n,1);
for i=1:n
y(i)=x(i)-3*x(i)*(sin(x(i))/3-0.66)+2;
end
% %Projection operator
function y=Pc_P3(x)
y=max(x,-5); 

 %------Problem 4------
 function y=F_P4(x)
%Monotone nonlinear equations
n=length(x);
y=ones(n,1);
for i=1:n
    y(i)=x(i)-sin(abs(x(i)-1));
end
% %Projection operator
function y=Pc_P4(x)
n=length(x);
sum(x)<=n && min(x)>-1;
   y=x;
   
 %------Problem 5------
function y=F_P5(x)
%Monotone nonlinear equations
n=length(x);
y=ones(n,1);
y(n)=x(n)-0.1*x(n)^2;
for i=1:(n-1)
    y(i)=x(i)-0.1*x(i+1)^2;
end
%Projection operator
function y=Pc_P5(x)   
y=max(x,-5);

%------Problem 6------
function y=F_P6(x)
n=length(x);
y=ones(n,1);
y(1)=x(1)+sin(x(1))-1;
y(n)=x(n)+sin(x(n))-1;
for ii=2:n-1
    y(ii)=-x(ii-1)+2*x(ii)+sin(x(ii))-1;
end
%Projection operator
function y=Pc_P6(x)
 y=max(x,0);

%------Problem 7------
function y=F_P7(x)
n=length(x);
y=ones(n,1);
y(1)=exp(x(1))-1;
for i=2:n
    y(i)=exp(x(i))+x(i)-1;
end
%Projection operator
function y=Pc_P7(x)
y=max(x,0);

 %------Problem 8------
function y=F_P8(x)
%Monotone nonlinear equations
n=length(x);
y=ones(n,1);
y(1)=x(1)*(x(1)^2+x(2)^2)-1;
for i=2:n-1
    y(i)=x(i)*(x(i-1)^2+2*x(i)^2+x(i+1)^2)-1;
end
y(n)=x(n)*(x(n-1)^2+2*x(n)^2+x(n)^2)-1;
%Projection operator
function y=Pc_P8(x)
    
y=max(x,0);

%------Problem 9------
function y=F_P9(x)
n=length(x);
y=ones(n,1);
y(1)=2.5*x(1)+x(2)-1;
for i=2:n-1
    y(i)=x(i-1)+2.5*x(i)+x(i+1)-1;
end
y(n)=x(n-1)+2.5*x(n)-1;
% %Projection operator
function y=Pc_P9(x)
    
y=max(x,-3);

%------Problem 10-----
function y=F_P10(x)
n=length(x);
y=ones(n,1);
for i=1:n
     y(i)=2*x(i)-sin(x(i));
end
% %Projection operator
function y=Pc_P10(x)
y=max(x,-2);