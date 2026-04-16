function TSID( )

%%%%%%%%%%%%%%%%%问题选取及维数设置%%%%%%%%%%%
tic;
problem =8;  % =1,2,3,4,5
n =50000;
% n =100000;
%%%%%%%%%%%%%%%%%%%%获取初始点%%%%%%%%%%%%%%%%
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
%%%%obtain the given initial point whose each component is the same 
% xk = rand(n,1);

%%%%%%%%%%%%%%%%%%%%获取初始点%%%%%%%%%%%%%%%%
%%%%%obtain the given initial point whose each component is different
%给定初始点x_0%
%xk=3*ones(n,1);

%初始点x_1%设定x_1=x0
x_k=xk;
%初始点x_2%设定x_2=x0
c_k=x_k;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%参数初始化%%%%%%%%%%%%%%%
beta = 0.3;
sigma = 0.001;
iter = 0;
nf = 0;
%r=0.24;
%v=1.7;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%算法开始执行%%%%%%%%%%%%%% 

%%%%%%%%%%%%%%%%%调用测试函数%%%%%%%%%%%%%%
if problem==1
    F=@F_P1; 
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
%Step1%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
wk=xk+0.1*(xk-x_k)-0.14412*(x_k-c_k);
fk = F(wk);
nf = nf+1;
dk = -fk;
%计算Step1的norm(F(wk)),判断norm(F(wk))=<10^(-5)停止;norm(F(wk))>10^(-5)下一步迭代
%%%%%%%%%%%%%%%%%开始迭代%%%%%%%%%%%%%%%%%%
%Step2%%%
while norm(fk) > 10^(-5)
    alphak=1;
    zk = wk + alphak*dk;
    fzk = F(zk);
    nf=nf+1;
    %Step3%%%
    while (-fzk'*dk < sigma*alphak*norm(fzk)*norm(dk)^2 & alphak>10^(-10))
        alphak =beta*alphak;
        zk = wk + alphak*dk;
        fzk = F(zk);
        nf = nf+1;
    end
     %Step4%%%
    muk = fzk'*(wk-zk)/norm(fzk)^2;
    xk1= wk - muk*fzk;
    xknew = Pc(xk1);
    wknew=xknew+0.1*(xknew-xk)-0.14412*(xk-x_k);
    fknew = F(wknew);
    nf = nf+1;
    %yk=fknew-fk;
    sk=zk-wk;
    %搜索方向%%%%%%%%%%%%%%%%
   rk=(fknew'*sk)/(fk'*dk); 
    betak=(fknew'*fk)/(fk'*dk); 
    dknew=-fknew-betak*sk+rk*fk;
    %%%%Preparations for the next iteration
    fk = fknew; 
    x_k = xk;
    xk = xknew;
    wk=wknew;
    dk = dknew;
    iter = iter +1; 
end
toc; 
%output file  
diary dataTSID_eq.m
      fprintf('%5i&%5i& %5i&%.4f&  %.5e\n',n,iter,nf,toc,norm(fk))        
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