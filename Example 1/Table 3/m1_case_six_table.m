% 时间：2024.7.20--通式--并画出m=n,a作为横坐标，误差作为纵坐标的图像变化
%精确解：e^t*cos(pi*x) +1  ;  a(x)=sin(pi*x)+2  ; 变系数扩散方程--周期边界条件--通式
%只包含第一种case  --结果输出成可以表格形式，需要提确定参数，且不变，在不同步长下进行计算
%包含质量守恒的图像

clc;clear;
xl=0;xr=2;tend=1;
% Number = [10,20,30,40];
Number = [10,20]
%-------HOF8参数取值方案
r= 9*sqrt(3/119);            %m
a2 =(-27 + 20 *(r^2))/5760;
%-----------------------------------
norm_l=[];    %在不同步长下的误差无穷范数储存盒子-（最后的时间层）
norm_2=[];    %在不同步长下的误差二范数储存盒子-（最后的时间层）
norm_ul=[];
norm_u2=[];
%--------构造矩阵中的元素--------------------------------------------------------------------------------------------------------------
        s=r;                       % n  
        vi=(1/60)*(60 + 360*a2 +10*r -10* r^2- 3*r^3-10*s+10*r*s+3*r^2*s-10*s^2-3*r*s^2+3*s^3 );
        vi_1=(1/180) * (-720 * a2 + 20 *r + 15* r^2 + 3 *r^3 - 20 *s - 15 *s*r - 3 *r^2 * s + 15 *s^2 + 3* r* s^2 - 3 *s^3);
        vip_1=(1/60) *  (-240*a2 - 20* r + 5 *r^2 + 3* r^3 + 20 *s - 5* r *s - 3* r^2 *s + 5* s^2 + 3 *r *s^2 - 3 *s^3);
        vip_2=(1/180)* (180*a2 + 10 *r - 3* r^3 - 10* s + 3* r^2* s - 3 *r *s^2 + 3* s^3);
        %----------------------------------------------------------------------------
        ui_1=(-9 + 2* r^2)/(8 );
        ui_2=(1 - 2* r^2)/(24);
        uip_1=(9 - 2 *r^2)/(8 );
        uip_2=(-1 + 2 *r^2)/(24);       %  m=n的case
 %-------拟定好步长-构造矩阵（划分个数决定着矩阵的大小）--------------------------------
        for o = 1:length(Number)
            n = Number(o);
            h=(xr-xl)/n;          
            pnode=linspace(xl+(h/2),xr-(h/2),n);    %中心点
            unode=linspace(xl,xr,n+1);              %正常节点

%-------------构造矩阵
            main_diag = vi* ones(n, 1); % 主对角线
            upper_diag1 =vip_1* ones(n - 1,1); % 上1对角线
            upper_diag2 =vip_2 * ones(n - 2,1); % 上2对角线
            lower_diag1 =vi_1 * ones(n - 1,1); % 下1对角线
            lower_diag2 =a2 * ones(n - 2,1); % 下2对角线
            A_x = diag(main_diag) + diag(upper_diag1, 1) + diag(lower_diag1, -1)+diag(upper_diag2, 2) + diag(lower_diag2, -2);
            A_x(1,end)=vi_1;
            A_x(1,end-1)=a2;
            A_x(2,end)=a2;
            A_x(end,1)=vip_1;
            A_x(end,2)=vip_2;
            A_x(end-1,1)=vip_2;

        %-----------------------------第一个式子中的deta-------------------------------------------
            Deta1_main = uip_1 * ones(n, 1); % 主对角线
            Deta1_upper =  uip_2 *ones(n-1, 1); % 上方第一对角线
            Deta1_lower1 = ui_1 * ones(n-1, 1); % 下方第一对角线
            Deta1_lower2 = ui_2 * ones(n-2, 1); % 下方第二对角线

            % 使用 diag 函数构建矩阵
            Deta_1 = diag(Deta1_main) + diag(Deta1_lower1, -1) + diag(Deta1_upper, 1) + diag(Deta1_lower2, -2);

            % 设置特定的矩阵元素
            Deta_1(1,end)=ui_1;
            Deta_1(1,end-1)=ui_2;
            Deta_1(2,end)=ui_2;                     
            Deta_1(end,1)=uip_2;

            % 缩放矩阵
            Deta_1 =  Deta_1/(h);
        %--------------------------第二个式子deta构造-----------------------------------------------
            Deta2_main =ui_1 * ones(n, 1); % 主对角线
            Deta2_upper1 =uip_1 * ones(n-1, 1); % 上方第一对角线
            Deta2_lower = ui_2 * ones(n-1, 1); % 下方第一对角线
            Deta2_upper2 = uip_2 * ones(n-2, 1); % 上方第二对角线

            % 使用 diag 函数构建矩阵
            Deta_2 = diag(Deta2_main) +  diag(Deta2_lower, -1) +  diag(Deta2_upper1, 1) + diag(Deta2_upper2, 2);

            % 设置特定的矩阵元素
            Deta_2(1, end) = ui_2;
            Deta_2(end-1, 1) = uip_2;
            Deta_2(end, 1) = uip_1;
            Deta_2(end, 2) = uip_2;

            % 缩放矩阵
            Deta_2 = (1 / h) * Deta_2;
        %---------------------------a(x)-------------------------------------------
             a_x =sin(pi*unode(2:end))+2; 
             a_x=diag(a_x);    %从3/2 开始的

        %--------------------------------------------------------------------------
             p1=cos(pi*pnode)+1;   %初始值
             p1=p1';
             dt=h^4;   %时间步长
             re={};
             re{end+1}=p1;
             total_mass = sum(re{1}) * h; % 初始总量
              F_all=0;  %质量守恒里的F初始设置为0 
              error_all={}
              error_all{1}=p1*0  ;  %初始误差
              norm_all=0 ;    %初始误差二范数
        %     F=zeros(n,1);
        %     %p(n+1)的系数矩阵
               M=(1/dt) * A_x  - (1/2) * Deta_1 * a_x * inv(A_x) * Deta_2 ;
        % %     %p(n)的系数矩阵
               N=(1/dt) * A_x  + (1/2) * Deta_1 * a_x * inv(A_x) * Deta_2 ;  
        %------------------------------------------原项以及最后计算过程-----------------------------------------------------------------------
            t=0;
            while t(end)<tend
                t(end+1)=t(end)+dt;
                F=exp(t(end)-dt/2) * pi^2*sin(pi*pnode).*cos(pi*pnode)+ exp(t(end)-dt/2) *(sin(pi*pnode)+2).*( pi^2* cos(pi*pnode))+... 
                    exp(t(end)-dt/2) *(cos(pi*pnode));
                pnew=M\(N * re{end}+ A_x * F');
                re{end+1}=pnew;  
                total_mass(end+1) = sum(re{end}) * h;
                F_all(end+1) = F_all(end)*h*dt +sum(F) * h*dt;
                error_all{end+1} =((exp(t(end)) .* cos(pi * pnode')+1) - re{end})./(exp(t(end)) .* cos(pi * pnode')+1) ;
                norm_all(end+1)  =  sqrt(h) * norm( error_all{end},2);
            end
                p_exact = exp(t(end)) .* cos(pi * pnode')+1;          %最后一个时间层上的精确解
                error = (re{end}- p_exact);                     %最后一个时间层上数值解与精确解之间的误差
                norm_l(end+1) = max(error);                        %最后一个时间层上误差的无穷范数
                norm_2(end+1) = sqrt(h) * norm(error,2) ;          %最后一个时间层上误差的二范数 
                               %计算导数
                u_end = a_x * inv(A_x) * Deta_2 * re{end};
                u_exact = -pi * exp(t(end))* sin(pi * unode(2:end)').*(sin(pi*unode(2:end)')+2 );
                error_u = (u_end- u_exact);
                norm_ul(end+1) = max(error_u); 
                norm_u2(end+1) = sqrt(h) * norm(error_u,2) ;     
        end
  
 order_1={};   %误差的无穷范数---收敛阶
 order_2={};   %误差的二范数---收敛阶
 order_u1={};   %误差的无穷范数---收敛阶
 order_u2={};   %误差的二范数---收敛阶
 for i = 1:length(Number)-1  
     order_1{end+1} = log(norm_l(i)/norm_l(i+1)) / log((1/Number(i))/(1/Number(i+1)))  
     order_2{end+1} = log(norm_2(i)/norm_2(i+1)) / log((1/Number(i))/(1/Number(i+1)));
          %计算导数的收敛阶
     order_u1{end+1} = log(norm_ul(i)/norm_ul(i+1)) / log((1/Number(i))/(1/Number(i+1)));  
     order_u2{end+1} = log(norm_u2(i)/norm_u2(i+1)) / log((1/Number(i))/(1/Number(i+1)))
     
 end
%----表格制作---------
% 初始化一个单元数组
order_table = cell(length(Number) + 1, 9);
% 填写表头
order_table(1, :) = {'h', 'p_error_1', 'p_order_1', 'p_error_2', ...
                     'p_order_2', 'u_error_1', 'u_order_1', 'u_error_2', 'u_order_2'};
% 填写数值部分
for i = 1:length(Number)
    order_table{i+1, 1} = Number(i);
    order_table{i+1, 2} = norm_l(i);
    order_table{i+1, 4} = norm_2(i);
    order_table{i+1, 6} = norm_ul(i);
    order_table{i+1, 8} = norm_u2(i);
end

% 填写阶数部分
for i = 1:length(order_1)
    order_table{i+2, 3} = order_1{i};
    order_table{i+2, 5} = order_2{i};
    order_table{i+2, 7} = order_u1{i};
    order_table{i+2, 9} = order_u2{i};
end

