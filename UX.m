clear all
tic
% 模型验证&主程序(注：程序中找根精度和nk=250适合有限源均质系统，两层系统的找根精度和nk取值得再试试
global    H L Cv Ch  R1 R2  R3 R4 nk 
Cv=5e-5/9.8/1.25;
Ch=4e-5/9.8/1.25;
H=6;
L=4;
R1=5;
R2=5;
R3=5;
R4=5;


%% z瞬态求解

dt0=0;
ii=0;
      for z0=[dt0+0.00000001:0.00000001:0.01 0.01:0.000001:0.1 0.1:0.0001:1 1:0.001:100]
     % for z0=[dt0+0.000000001:0.00000001:0.001 0.001:0.000001:0.01 0.01:0.00001:0.1 0.1:0.001:100 100:0.01:1000]
   
    ii=ii+1;
    f(ii)=TransMaz(z0);
    zz0(ii)=z0;
end
index=find(diff(sign(f)));
m=length(index) ;

betaz=zeros(m,1);
for ii=1:m
    nn=index(ii);
    Tsz=@(betas)TransMaz(betas);
    betaz(ii)=fzero(Tsz,[zz0(nn),zz0(nn+1)]);
%     beta(i)=fzero(@TransMa,[x0(nn+1),x0(nn)]);
end
lamz=betaz;
jieshuz=length(betaz);
%plot(x0,f);
toc
%% z瞬态分量系数
for m=1:jieshuz  %根据根的个数循环
    bbb=lamz(m);  
    la=(bbb/Cv)^0.5;
    a0=la;
    b0=-R1/H;
    a1=la*cos(la*H)+R2*sin(la*H)/H; 
    b1=-la*sin(la*H)+R2/H*cos(la*H);
    az(m)=b0;
    bz(m)=-a0;
    j(m)=a0*b1-a1*b0;
end

%% zCalculate Cm（用正交特性求得的系数）

for m=1:jieshuz
    shang=0;xia=0;
    la=(lamz(m)/Cv)^0.5;   
    %均布荷载
 %    f1=@(zs)(10*((az(m)*sin(la*zs))+(bz(m)*cos(la*zs)))) ;
 %           f2=@(zs)(((az(m)*sin(la*zs))+(bz(m)*cos(la*zs))).^2);
 % 
 % shang=integral(f1,0,H);
 %           xia=integral(f2,0,H);
 shang=az(m)/la*(1-cos(la*H))+bz(m)/la*sin(la*H);
 xia=az(m)^2*(0.5*H-0.25*sin(2*la*H)/la)+0.5*az(m)*bz(m)/la*(1-cos(2*la*H))+bz(m)^2*(0.5*H+0.25*sin(2*la*H));
Cz(m)=shang/xia;
end

%% x瞬态求解
dt0=0;
ii=0;
     % for x0=[dt0+0.0000000001:0.0000000001:0.001 0.001:0.00000001:0.01 0.01:0.00001:0.1 0.1:0.0001:100 100:0.01:1000]
        for x0=[dt0+0.000000001:0.000000001:0.01 0.01:0.0000001:0.1 0.1:0.00001:1 1:0.001:100] 
  % for x0=dt0+[0:0.00000001:0.01 0.01:0.000001:1 1:0.0001:10  10:0.001:100]  
    ii=ii+1;
    g(ii)=TransMax(x0);
    xx0(ii)=x0;
end
index=find(diff(sign(g)));
n=length(index) ;

betax=zeros(n,1);
for ii=1:n
    nn=index(ii);
    Tsz=@(betas)TransMax(betas);
    betax(ii)=fzero(Tsz,[xx0(nn),xx0(nn+1)]);
%     beta(i)=fzero(@TransMa,[x0(nn+1),x0(nn)]);
end
lamx=betax;
jieshux=length(betax);
%plot(x0,f);
toc


%% x瞬态分量系数
for m=1:jieshux  %根据根的个数循环
    bbb=lamx(m);  
    la=(bbb/Ch)^0.5;
a0=la;
    b0=-R3/L;
    a1=la*cos(la*L)+R4*sin(la*L)/L; 
    b1=-la*sin(la*L)+R4/L*cos(la*L);
    ax(m)=b0;
    bx(m)=-a0;
    j2(m)=a0*b1-a1*b0;
end


%% xCalculate Cm（用正交特性求得的系数）

for m=1:jieshux
    shang=0;xia=0;
    la=(lamx(m)/Ch)^0.5;   
    %均布荷载
 %    f1=@(xs)((ax(m)*sin(la*xs))+(bx(m)*cos(la*xs))) ;
 %           f2=@(xs)(((ax(m)*sin(la*zs))+(bx(m)*cos(la*zs))).^2);
 % 
 % shang=integral(f1,0,L);
 %           xia=integral(f2,0,L);
           %均布
           shang=100*(ax(m)/la*(1-cos(la*L))+bx(m)/la*sin(la*L));

 %梯形荷载
       % 定义被积函数  
% ff = @(x) arrayfun(@(xi) ...
%     (100 * xi .* (ax(m)*sin(la*xi)+bx(m)*cos(la*xi))) * (xi >= 0 & xi < 1) + ...
%     (100 * (ax(m)*sin(la*xi)+bx(m)*cos(la*xi))) * (xi >= 1 & xi < 3) + ...
%     ((-100 * xi + 400) * (ax(m)*sin(la*xi)+bx(m)*cos(la*xi))) * (xi >= 3 & xi <= 4), x);
% 
% a = 0;
% b = 4;  
 % shang=((100*ax(m)*(sin(la) - la*cos(la)))/la^2 + (100*bx(m)*(cos(la) + la*sin(la) - 1))/la^2)+...
 %     (100*bx(m)*(2*sin(la) - 4*sin(la)^3))/la - (400*ax(m)*cos(la)*(cos(la)^2 - 1))/la+...
 %     -(la*(100*bx(m)*sin(3*la) - 100*ax(m)*cos(3*la)) - 100*bx(m)*cos(3*la) + 100*bx(m)*cos(4*la) - 100*ax(m)*sin(3*la) + 100*ax(m)*sin(4*la))/la^2;           

           %抛物线
% ff = @(x) ((-0.6*x.^2+6*x).*(ax(m)*sin(la*x)+bx(m)*cos(la*x)));    
%  a=0;  
%  b=10;    
% shang=integral(ff, a, b); 
 xia=ax(m)^2*(0.5*L-0.25*sin(2*la*L)/la)+0.5*ax(m)*bx(m)/la*(1-cos(2*la*L))+bx(m)^2*(0.5*L+0.25*sin(2*la*L));
Cx(m)=shang/xia;
end

%% 孔压分布
dad=0;
tt=5*24*3600;
for X=0:0.1:4
    dad=dad+1;
dd=0;
for m=1:jieshuz
    la=(lamz(m)/Cv)^0.5;
    dd=Cz(m)/la*(az(m)-az(m)*cos(la*H)+bz(m)*cos(la*H))*exp(-lamz(m)*tt)+dd;
end
cc=0;
for m=1:jieshux
    la=(lamx(m)/Ch)^0.5;
    cc=Cx(m)*(ax(m)*sin(la*X)+bx(m)*cos(la*X))*exp(-lamx(m)*tt)+cc;
end
kongya(dad,1)=X;
kongya(dad,2)=1-cc*dd/100/6;
end

toc
%%

function Flam=TransMaz(betas)
global     L Ch Cv H R1 R2 
% T=cell(1,length(L));
lam=(betas/Cv)^0.5;  
    a0=lam;
    b0=-R1/H;
    a1=lam*cos(lam*H)+R2/H*sin(lam*H); 
    b1=-lam*sin(lam*H)+R2/H*cos(lam*H);

Flam=a0*b1-a1*b0;
% Flam=[lam*cos(lam*L(length(L),1)) -lam*sin(lam*L(length(L),1))]*T{length(L)}*[1;0];
end
function Flamx=TransMax(betas)
global     L Ch Cv H R1 R2 R3 R4
% T=cell(1,length(L));
lam=(betas/Ch)^0.5;  
    a0=lam;
    b0=-R3/L;
    a1=lam*cos(lam*L)+R4/L*sin(lam*L); 
    b1=-lam*sin(lam*L)+R4/L*cos(lam*L);
Flamx=a0*b1-a1*b0;
% Flam=[lam*cos(lam*L(length(L),1)) -lam*sin(lam*L(length(L),1))]*T{length(L)}*[1;0];
end