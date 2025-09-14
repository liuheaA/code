%2024.8.30---包含1种情况  ---周期边界条件
%只包含第一种case  --结果输出成可以表格形式，需要提确定参数，且不变，在不同步长下进行计算
%High Order Compact Block-Centered Finite Difference Schemes for Elliptic  变系数扩散方程--周期边界条件--通式
%and Parabolic Problems 中的算例4
clc;clear;
xl=0;xr=1;yl=0;yr=1;tend=1;
% Number = [10,20,30,40];
Number = [10,20];
%------------HOF4d参数取值-----------------
r_values = -2;
a2_values = 0;
%------------------------------------------
norm_l=[];    %在不同步长下的误差无穷范数储存盒子-（最后的时间层）
norm_2=[];    %在不同步长下的误差二范数储存盒子-（最后的时间层）
norm_ux2=[]; 
norm_uy2=[];
norm_u2=[]; 
%-----------构造矩阵中的元素
               r = r_values;              %m
               a2 = a2_values
                s = (sqrt(25 - 6*r^2)/sqrt(6));
                vi=(1/60)*(60 + 360*a2 +10*r -10* r^2- 3*r^3-10*s+10*r*s+3*r^2*s-10*s^2-3*r*s^2+3*s^3 );
                vi_1=(1/180) * (-720 * a2 + 20 *r + 15* r^2 + 3 *r^3 - 20 *s - 15 *s*r - 3 *r^2 * s + 15 *s^2 + 3* r* s^2 - 3 *s^3);
                vip_1=(1/60) *  (-240*a2 - 20* r + 5 *r^2 + 3* r^3 + 20 *s - 5* r *s - 3* r^2 *s + 5* s^2 + 3 *r *s^2 - 3 *s^3);
                vip_2=(1/180)* (180*a2 + 10 *r - 3* r^3 - 10* s + 3* r^2* s - 3 *r *s^2 + 3* s^3);
       %------------------------------
                 ui_1=(-6 + 12*r - 2 *sqrt(6)* sqrt(25 - 6*r^2) - 3* sqrt(6)*r* sqrt(25 - 6*r^2))/(72 );
                ui_2=(-22 - 12*r +2* sqrt(6)* sqrt(25 - 6*r^2) + sqrt(6)*r* sqrt(25 - 6*r^2))/(72 );
                uip_1=(6 + 12*r - 2* sqrt(6)* sqrt(25 - 6 *r^2) + 3* sqrt(6)*r* sqrt(25 - 6*r^2))/(72 );
                uip_2=(22 - 12*r + 2 *sqrt(6)* sqrt(25 - 6 *r^2) - sqrt(6)*r *sqrt(25 - 6*r^2))/(72 );  
%-------拟定好步长-构造矩阵（划分个数决定着矩阵的大小）--------------------------------
for i = 1:length(Number)
    n = Number(i);
    h=(xr-xl)/n;           %x和y方向间距一样，h用一个
    dt=h^2;
    pnode_x=linspace(xl+(h/2),xr-(h/2),n);
    pnode_y=linspace(yl+(h/2),yr-(h/2),n);
    unode_x=linspace(xl,xr,n+1);
    unode_y=linspace(yl,yr,n+1);
    [X_P,Y_P]=meshgrid(pnode_x,pnode_y);
    [X_U,Y_U]=meshgrid(unode_x,unode_y);
%----------构造矩阵-------------------------------------------------------------------------------------------------------
            main_diag = vi* ones(n, 1); % 主对角线
            upper_diag1 =vip_1* ones(n - 1,1); % 上1对角线
            upper_diag2 =vip_2 * ones(n - 2,1); % 上2对角线
            lower_diag1 =vi_1 * ones(n - 1,1); % 下1对角线
            lower_diag2 =a2 * ones(n - 2,1); % 下2对角线
            Ax_part = diag(main_diag) + diag(upper_diag1, 1) + diag(lower_diag1, -1)+diag(upper_diag2, 2) + diag(lower_diag2, -2);
            Ax_part(1,end)=vi_1;
            Ax_part(1,end-1)=a2;
            Ax_part(2,end)=a2;
            Ax_part(end,1)=vip_1;
            Ax_part(end,2)=vip_2;
            Ax_part(end-1,1)=vip_2;    
          %  disp(full(Ax_part)) ;
 %------------------------------------------------------------------------------------------------------------------
            unit=speye(n);
            A_x=kron(unit,Ax_part);   %A_x算子构造
         %     disp(full(A_x));
 %--------------------------------------------------------------------------------------------------------------------
            A_y=kron(Ax_part,unit);   %A_y算子构造
            %%%命令窗口进行显式检验
        %     disp(full(A_y));
 %----------------------------------------第2,3个式子的的德塔构造 —— 大德塔----------------------------------------------------------------------------
           Deta2_main = ui_1 * ones(n, 1); % 主对角线
           Deta2_upper1 =uip_1 * ones(n-1, 1); % 上方第一对角线
           Deta2_lower = ui_2 * ones(n-1, 1); % 下方第一对角线
           Deta2_upper2 = uip_2 * ones(n-2, 1); % 上方第二对角线
           Deta_part = diag(Deta2_main) +  diag(Deta2_lower, -1) +  diag(Deta2_upper1, 1) + diag(Deta2_upper2, 2);
% ------设置特定的矩阵元素
           Deta_part(1, end) = ui_2;
           Deta_part(end-1, 1) = uip_2;
           Deta_part(end, 1) = uip_1;
           Deta_part(end, 2) = uip_2;                       
           Deta_part = (1 / h) * Deta_part;  
%-----------------------------------------------------------------------------------------------------------------------
           Deta_x=kron(unit,Deta_part);   %Deta_x算子构造
            %%%命令窗口进行显式检验
        %     disp(full(Deta_x));    
%-----------------------------------------------------------------------------------------------------------------------
            Deta_y=kron(Deta_part,unit);   %Deta_y算子构造
            %%%命令窗口进行显式检验
        %     disp(full(Deta_y));   
%-------------------------------------第1个式子的的德塔构造---------------------------------------------------------------------------
            Deta1_main = uip_1 * ones(n, 1); % 主对角线
            Deta1_upper =  uip_2 *ones(n-1, 1); % 上方第一对角线
            Deta1_lower1 = ui_1 * ones(n-1, 1); % 下方第一对角线
            Deta1_lower2 = ui_2 * ones(n-2, 1); % 下方第二对角线
            Deta_1_part = diag(Deta1_main) + diag(Deta1_lower1, -1) + diag(Deta1_upper, 1) + diag(Deta1_lower2, -2);
 %----------- 设置特定的矩阵元素
            Deta_1_part(1,end)=ui_1;
            Deta_1_part(1,end-1)=ui_2;
            Deta_1_part(2,end)=ui_2;                  
            Deta_1_part(end,1)=uip_2;
            Deta_1_part =  Deta_1_part/(h);  
%-----------------------------------------------------------------------------------------------------------------
                Deta_1_x=kron(unit,Deta_1_part);   %第1个式子的Deta_x算子构造
            %     disp(full(Deta_x));    
%------------------------------------------------------------------------------------------------------------------
                Deta_1_y=kron(Deta_1_part,unit);   %第1个式子的Deta_y算子构造
            %   disp(full(Deta_y));   
%-------------------------------------------------------------------------------------------------------------------
                 a_x = (2 + cos(2*pi.*unode_x(2:end))); 
                 a_x_part=diag(a_x);
                 a_y_part = a_x_part; % 此算例两个系数相同，u_x，u_y分布也相同  
                 a_x=kron(unit,a_x_part);          %  对角矩阵a_x
            %     disp(full(a_x));    
%---------------------------------------------------------------------------------------------------------------------
                 a_y=kron(a_y_part,unit);     %  对角矩阵a_y
            %    disp(full(a_y));    
 %--------------------------------------------------------------------------
    %p(n+1)的系数矩阵
     M=(1/dt) * A_x * A_y - (1/2) * A_y * Deta_1_x * a_x * inv(A_x) * Deta_x - (1/2) * A_x * Deta_1_y * a_y * inv(A_y) * Deta_y;
    %p(n)的系数矩阵
     N=(1/dt) * A_x * A_y + (1/2) * A_y * Deta_1_x * a_x * inv(A_x) * Deta_x + (1/2) * A_x * Deta_1_y * a_y * inv(A_y) * Deta_y;

 %------------------------------求解方程的初值设定--------------------------------------------------------------
        p1=cos(2*pi*X_P).*cos(2*pi*Y_P);   %初始值
        p1=p1';                            %转置变成列向量
        p1=p1(:);                          %该列向量是以行为展开的-符合计算逻辑
        re_num={};                         % 储存数值解的元胞盒子
        re_num{end+1}=p1;                  %初始值先放进去     
        F=zeros(n*n,1);                    %原项
 %----------------------------------计算数值解--误差范数-------------------------------------------------------------------------
 t=0; 
 while t(end)<tend
          t(end+1)=t(end)+dt;
          a=0;
            for k=1:n
                for l=1:n
                    a=a+1;
                    x=X_P(k,l);
                    y=Y_P(k,l);
                    F(a)=2*pi*exp(t(end)-(dt/2))*(-2*pi*sin(2*pi*x))*(sin(2*pi*x)*cos(2*pi*y))+2*pi*exp(t(end)-(dt/2))*(4*pi+2*pi*cos(2*pi*x))*(cos(2*pi*x)*cos(2*pi*y))+...
                         2*pi*exp(t(end)-(dt/2))*(-2*pi*sin(2*pi*y))*(cos(2*pi*x)*sin(2*pi*y))+2*pi*exp(t(end)-(dt/2))*(4*pi+2*pi*cos(2*pi*y))*(cos(2*pi*x)*cos(2*pi*y))+...
                         exp(t(end)-(dt/2))*cos(2*pi*x)*cos(2*pi*y);
                 end
            end
        pnew=M\(N*re_num{end}+ A_x * A_y* F);
        re_num{end+1}=pnew; 
 end
     P_exact=exp(t(end)).*cos(2*pi*X_P).*cos(2*pi*Y_P);    %最后一个时间层上的精确解---时间层不是tend而是t(end)
     P_exact=P_exact';
     P_exact=P_exact(:);
     error=abs(P_exact-re_num{end}(:));                        %最后一个时间层上误差的绝对值
     norm_l(end+1) = max(error);                        %i,j需要传入，保持与主函数一样  %最后一个时间层上误差的无穷范数
     norm_2(end+1) = sqrt(h^2).*norm(error,2) ;             %最后一个时间层上误差的二范数 ,%最后一个时间层上误差的二范数  %因为二维乘以两个根号h，sqrt(h^2)= h

   %计算导数--通量     
     ux_exact = (2 + cos(2*pi.*X_U(2:end,2:end))).*(2*pi*exp(t(end)).*sin(2*pi*X_U(2:end,2:end)).*cos(2*pi*Y_P)) ;     %通量的最后一个时间层上的精确解
     ux_end = -a_x * inv(A_x) * Deta_x * re_num{end};
     ux_exact=ux_exact';
     ux_exact=ux_exact(:);
     error_ux=abs(ux_exact-ux_end(:));                        %最后一个时间层上误差的绝对值
     norm_ux2(end+1) = sqrt(h^2).*norm(error_ux,2) ;     %最后一个时间层上误差的二范数  %因为二维乘以两个根号h，sqrt(h^2)= h

     uy_exact =(2 + cos(2*pi.*Y_U(2:end,2:end))).*(2*pi*exp(t(end)).*cos(2*pi * X_P).* sin(2*pi*Y_U(2:end,2:end)))   ;                 %最后一个时间层上的精确解
     uy_end = -a_y * inv(A_y) * Deta_y * re_num{end};
     uy_exact=uy_exact';
     uy_exact=uy_exact(:);
     error_uy=abs(uy_exact-uy_end(:));                        %最后一个时间层上误差的绝对值
     norm_uy2(end+1) = sqrt(h^2).*norm(error_uy,2) ;     %最后一个时间层上误差的二范数  %因为二维乘以两个根号h，sqrt(h^2)= h
     norm_u2(end+1)=sqrt(  norm_ux2(end)^2 + norm_uy2(end) ^2  ); 
end
%-------收敛阶运算------------------------------------------------------------------------------------------
 order_1={};   %误差的无穷范数---收敛阶
 order_2={};   %误差的二范数---收敛阶
 order_u2={};   %通量误差的二范数---收敛阶
 
 for i = 1:length(Number)-1   
     order_1{end+1} = log(norm_l(i)/norm_l(i+1)) / log((1/Number(i))/(1/Number(i+1)))  % 应该把Nunber5去掉 第一个结果不好
     order_2{end+1} = log(norm_2(i)/norm_2(i+1)) / log((1/Number(i))/(1/Number(i+1)))
     order_u2{end+1} = log(norm_u2(i)/norm_u2(i+1)) / log((1/Number(i))/(1/Number(i+1)))    
 end
 
%----------------------------------表格制作-------------------------------------------
% 初始化一个单元数组
order_table = cell(length(Number) + 1, 7);
% 填写表头
order_table(1, :) = {'h', 'p_error_1', 'p_order_1', 'p_error_2', ...
                     'p_order_2', 'u_error_2', 'u_order_2'};
% 填写数值部分
for i = 1:length(Number)
    order_table{i+1, 1} = Number(i);
    order_table{i+1, 2} = norm_l(i);
    order_table{i+1, 4} = norm_2(i);
    order_table{i+1, 6} = norm_u2(i);
end

% 填写阶数部分
for i = 1:length(order_1)
    order_table{i+2, 3} = order_1{i};
    order_table{i+2, 5} = order_2{i};
    order_table{i+2, 7} = order_u2{i};
end




