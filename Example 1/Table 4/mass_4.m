% 时间：2024.7.20--通式--并画出m=n,a作为横坐标，误差作为纵坐标的图像变化
%精确解：e^t*cos(pi*x) +1  ;  a(x)=sin(pi*x)+2  ; 变系数扩散方程--周期边界条件--通式
%只包含第一种case  --结果输出成可以表格形式，需要提确定参数，且不变，在不同步长下进行计算
%包含质量守恒的图像---无原项 --解析解为exp(-0.01t) .*sin(2*pi*x)+1，b（x）=1/(400*pi^2)     

clc;clear;close all
xl=0;xr=2;tend=100
Number = [30]

%-------4阶数值格式参数
 r_values = sqrt(2)/2;
 a2_values =0;
 %------------------------
%   r_values = sqrt(2);
%  a2_values =0;
%---6阶格式参数
% %  r_values = (3*sqrt(15))/10;
%   r_values = 0;
%  a2_values =(r_values^2)/288-3/640;
%-----8阶格式参数
% r_values= 9*sqrt(3/119);            %m
% a2_values =(-27 + 20 *(r_values^2))/5760;

norm_l=[];    %在不同步长下的误差无穷范数储存盒子-（最后的时间层）
norm_2=[];    %在不同步长下的误差二范数储存盒子-（最后的时间层）
norm_ul=[];
norm_u2=[];
%--------构造矩阵中的元素--------------------------------------------------------------------------------------------------------------
        r = r_values;              %m
        s=r;                       % n  
        a2 = a2_values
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
             a_x =(1/(400*pi^2))*ones(length(unode)-1, 1);
             a_x=diag(a_x);    %从3/2 开始的

        %--------------------------------------------------------------------------
             p1=sin(2*pi*pnode)+1;   %初始值
             p1=p1';
%                dt=h^4;
                 dt=100/500;
             re={};
             re{end+1}=p1;
             S= A_x \ Deta_2;    % 只计算一次
             % 3) 构造 M 和 N（用 S 代替 inv(A_x)*Deta_2）
            M = (1/dt) * A_x  - (1/2) * (Deta_1 * a_x * S);
            N = (1/dt) * A_x  + (1/2) * (Deta_1 * a_x * S);  
        %------------------------------------------原项以及最后计算过程-----------------------------------------------------------------------
            t=0;  
            
            while t(end)<tend
                t(end+1)=t(end)+dt;
                pnew=M\(N * re{end});
                re{end+1}=pnew;  
            end
            
                p_exact = exp(-0.01*t(end)) .* sin(2*pi * pnode')+1;          %最后一个时间层上的精确解
                error = (re{end}- p_exact);                     %最后一个时间层上数值解与精确解之间的误差
                norm_l(end+1) = max(error);                        %最后一个时间层上误差的无穷范数
                norm_2(end+1) = sqrt(h) * norm(error,2) ;          %最后一个时间层上误差的二范数 
                               %计算导数
                u_end = a_x *inv(A_x) * Deta_2 * re{end};
                u_exact = (2*pi * exp(-0.01*t(end))* cos(2*pi * unode(2:end)')).* (1/(400*pi^2)) ;
                error_u = (u_end- u_exact);
                norm_ul(end+1) = max(error_u); 
                norm_u2(end+1) = sqrt(h) * norm(error_u,2) ;     
        end
 
% 
            Nx =Number ;  %空间份数
            Nt = length(t);     %时间份数
            
            M0 = sum(re{1}) * h;    % 初始总质量      re是数值解  re{1}代表初始时刻的数值解             
            MASS_error=[];    
            
            % 数值解总质量
             for n = 1:Nt
                     M_num = sum(re{n}) * h;  
                     MASS_error(end+1) = abs(M_num - M0);
             end

            figure;

            subplot(2,1,1);  % 上半部分
            plot(t, MASS_error, 'r', 'LineWidth', 2);
            xlabel('Time'); ylabel('Relative error');
            title('Global Mass Conservation Check');
            grid on;
            
            
%-------------------质量误差表格-------------------------
tol = 1e-8; % 容差
index_02 = find(abs(t - 25) < tol);
index_04 = find(abs(t - 50) < tol);
index_06 = find(abs(t - 75) < tol);
index_08 = find(abs(t - 100) < tol);

% 显示索引
index=[index_02;index_04;index_06;index_08];

% ----表格制作---------
% 初始化一个单元数组
Mass_table = cell(2, 4);
% 填写表头
Mass_table(1, :) = { '25_MASS', '50_MASS', '75_MASS', ...
                     '100_MASS'};
% 填写数值部分
for i = 1:length(index)
    Mass_table{2, i} =MASS_error(index(i));
end
% 
% 
