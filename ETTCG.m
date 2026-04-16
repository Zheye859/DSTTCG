function ETTCG( )

%%%%%%%%%%%%%%%%%问题选取及维数设置%%%%%%%%%%%
tic;
problem = 8;
n =50000;
% n =100000;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 b=ones(n,1);
for i=1:n
%  b(i)=0.5;
%  b(i)=-1/8;
%  b(i)=-0.6;
%  b(i)=(3/4)^1;
%  b(i)=1/i;
end
xk=b;
%%%%btain the given initial point whose each component is the same 
% xk = rand(n,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%参数初始化%%%%%%%%%%%%%%%
rho = 0.4;
sigma = 10^(-4);
beta=1;
iter = 0;
nf = 0;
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
fk = F(xk);
nf = nf+1;
dk = -fk;
%%%%%%%%%%%%%%%%%开始迭代%%%%%%%%%%%%%%%%%%
while norm(fk)>10^(-5)
    tk=beta;
    zk = xk + tk*dk;
    fzk = F(zk);
    nf=nf+1;
    while (-fzk'*dk < sigma*tk*norm(fzk)*norm(dk)^2 & tk>10^(-10))
        tk = rho*tk;
        zk = xk + tk*dk;
        fzk = F(zk);
        nf = nf+1;      
    end
%     sk=tk*dk;
    alphak = fzk'*(xk-zk)/norm(fzk)^2;
    xk1 = xk - 1*alphak*fzk;
    xknew = Pc(xk1);
    fknew = F(xknew);
    nf = nf+1;
    yk = fknew-fk;
    sk=xknew-xk;
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     lambdak=1+max(0,-(dk'*yk)/(dk'*dk));
%     vk=yk+lambdak*dk;
%     %tk1=max(dk'*wk, fk'*fk);
%     %tk2=max(tk1,-fk'*dk);
%     %betak = (fknew'*yk)/tk2-(yk'*yk)*(fknew'*dk)/(tk2)^2;
%     %dknew=-fknew+betak*dk;
%     %%%%%%%%%%%%%%%%%%%%%
%     thetak=(fknew'*yk*norm(yk)*norm(yk)-sk'*sk)/max(sk'*vk,sk'*sk);
%     deltak=fknew'*vk*norm(vk)*norm(vk)-sk'*vk*thetak;
%     wk=fknew'*fknew+(fknew'*(sk-yk))*((sk-yk)'*fknew)/(sk'*vk+sk'*sk);
%     ak=(norm(yk)^2*(wk-fknew'*fknew)-thetak*(fknew'*yk-sk'*fknew))/deltak;
%    bk=(fknew'*yk*(fknew'*yk-sk'*fknew)-sk'*yk*(wk-fknew'*fknew))/deltak;
omegak=1+max(0,(-sk'*yk)/(norm(sk)^2));
yk1=yk+omegak*sk;
ak=max((norm(sk)^2/(sk'*yk1)-norm(yk1)^2/(sk'*yk1)),0);
dknew=-((sk'*yk1)/(norm(sk)^2))*fknew+((fknew'*yk1)/norm(sk)^2-ak*(fknew'*sk)/norm(sk)^2)*sk-((fknew'*sk)/norm(sk)^2)*yk1;
   %%%%%%%%%%%%%%%%%%%%%Y.H. Xiao, H. Zhu, "A conjugate gradient method to solve convex 
   %%%%%%%%%%%%%%%%%%%%%% constrained monotone equations with applications in compressive
   %%%%%%%%%%%%%%%%%%%%%% sensing", J. Math. Anal. Appl., Vol.405, pp.310-319, 2013.
    %lambdak = 1 + normfk^(-1)*max(0,-gammak'*tk*dk/norm(tk*dk)^2);
    %yk = gammak+ lambdak*tk*normfk*dk;
    %betak = 1.0/(dk'*yk)*(yk-2.0*dk*norm(yk)^2/(dk'*yk))'*fknew;
    % dknew = -fknew + betak*dk;
   %%%%%%%%%%%%%%%%%%%%%%%%%%%my new idea based on the CG_DESCENT method
    %yk=gammak+t*sk;
    %lambdak = 1 + max(0,-yk'*dk/norm(dk)^2); 
    %wk=yk+lambdak*dk;
    %betak = 1.0/(dk'*wk)*(yk-2*dk*norm(yk)^2/(dk'*wk))'*fknew;
    %dknew = -fknew + betak*dk;
    %%%%Preparations for the next iteration
    fk = fknew;   
    xk = xknew;
    dk = dknew;
    iter = iter +1; 
    
end
toc;
%output file  
diary dataETTCG_eq.m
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
y=max(x,-2);%%