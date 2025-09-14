%2024.8.29---包含三种情况--condition = 1; % 可以设置为1, 2, 或3   ---周期边界条件
%High Order Compact Block-Centered Finite Difference Schemes for Elliptic  变系数扩散方程--周期边界条件--通式
%and Parabolic Problems 中的算例4
clc;clear;
%------------------------划分网格------------------------------------------------------------
xl=0;xr=1;yl=0;yr=1;tend=1;
n= 20;
h=(xr-xl)/n; 
dt=h^3;
pnode_x=linspace(xl+(h/2),xr-(h/2),n);
pnode_y=linspace(yl+(h/2),yr-(h/2),n);
unode_x=linspace(xl,xr,n+1);
unode_y=linspace(yl,yr,n+1);
[X_P,Y_P]=meshgrid(pnode_x,pnode_y);
[X_U,Y_U]=meshgrid(unode_x,unode_y);
%--------------------------------------通式参数取值范围---------------------------------------------
dle=0.1;
rmin=1.4289915348674004918;
r_values =(rmin-(15*dle)):dle:(rmin+20*dle);
%----------------------------目标变量和通量误差范数--------------------------------------------------
matrix_size = [length(r_values), 1];
norm_1 = zeros(matrix_size);                          % 目标变量--存储无穷范数误差
norm_2 = zeros(matrix_size);                          % 目标变量--存储二范数误差  
norm_ux2 = zeros(matrix_size);                        % 通量分量--存储导数分量二范数误差
norm_uy2= zeros(matrix_size);                         % 通量分量--存储导数分量二范数误差
norm_u2= zeros(matrix_size);                          % 通量--存储导数二范数误差
%------------------------------求解方程的初值设定--------------------------------------------------------------
p1=cos(2*pi*X_P).*cos(2*pi*Y_P);   %初始值
p1=p1';                            %转置变成列向量
p1=p1(:);  %该列向量是以行为展开的-符合计算逻辑
%--------------------------------------------精确解----放到子函数里，因为需要t（end）---------------------------------------------------------------
% p_exact = exp(t(end)) .*           %最后一个时间层上的精确解---时间层不是tend而是t(end)
% u_exact = -pi * exp(t(end))* ;     %通量的最后一个时间层上的精确解
%-----------------------------通式选取----------------------------------------------------------------------------
condition = 1; % 可以设置为1, 2, 或 3 --- 对应着3种 case
%-----------------------------------------------------------------------------------------------------------------        
 % 循环遍历参数
    j=1;   %j=1是为了匹配子函数--因为此时只有一个a2
for i = 1:length(r_values)
    r = r_values(i);
    a2= (-27 + 20 *(r^2))/5760;
    % 根据条件设置s的值和公式结构
    switch condition
        case 1
               s = r;
               vi=(1/60)*(60 + 360*a2 +10*r -10* r^2- 3*r^3-10*s+10*r*s+3*r^2*s-10*s^2-3*r*s^2+3*s^3 );
               vi_1=(1/180) * (-720 * a2 + 20 *r + 15* r^2 + 3 *r^3 - 20 *s - 15 *s*r - 3 *r^2 * s + 15 *s^2 + 3* r* s^2 - 3 *s^3);
               vip_1=(1/60) *  (-240*a2 - 20* r + 5 *r^2 + 3* r^3 + 20 *s - 5* r *s - 3* r^2 *s + 5* s^2 + 3 *r *s^2 - 3 *s^3);
               vip_2=(1/180)* (180*a2 + 10 *r - 3* r^3 - 10* s + 3* r^2* s - 3 *r *s^2 + 3* s^3);
  %----------------------------------------------------------------------------
               ui_1=(-9 + 2* r^2)/(8 );
               ui_2=(1 - 2* r^2)/(24);
               uip_1=(9 - 2 *r^2)/(8 );  
               uip_2=(-1 + 2 *r^2)/(24);
               [norm_1, norm_2, norm_u2, error] = Matrix_2d( n,h,dt,tend,X_P,Y_P,X_U,Y_U,unode_x,p1,vi, vip_1, vip_2,vi_1, a2, uip_1,  uip_2, ui_1, ui_2,i,j,norm_1, norm_2,norm_ux2,norm_uy2, norm_u2);
         case 2
                s = -(sqrt(25 - 6*r^2)/sqrt(6));
                vi=(1/60)*(60 + 360*a2 +10*r -10* r^2- 3*r^3-10*s+10*r*s+3*r^2*s-10*s^2-3*r*s^2+3*s^3 );
                vi_1=(1/180) * (-720 * a2 + 20 *r + 15* r^2 + 3 *r^3 - 20 *s - 15 *s*r - 3 *r^2 * s + 15 *s^2 + 3* r* s^2 - 3 *s^3);
                vip_1=(1/60) *  (-240*a2 - 20* r + 5 *r^2 + 3* r^3 + 20 *s - 5* r *s - 3* r^2 *s + 5* s^2 + 3 *r *s^2 - 3 *s^3);
                vip_2=(1/180)* (180*a2 + 10 *r - 3* r^3 - 10* s + 3* r^2* s - 3 *r *s^2 + 3* s^3);
                %--------------------------------
                ui_1=(-6 + 12*r + 2 *sqrt(6)* sqrt(25 - 6*r^2) + 3* sqrt(6)*r* sqrt(25 - 6*r^2))/(72 );
                ui_2=(-22 - 12*r - 2* sqrt(6)* sqrt(25 - 6*r^2) - sqrt(6)*r* sqrt(25 - 6*r^2))/(72 );
                uip_1=(6 + 12*r + 2* sqrt(6)* sqrt(25 - 6 *r^2) - 3* sqrt(6)*r* sqrt(25 - 6*r^2))/(72 );
                uip_2=(22 - 12*r - 2 *sqrt(6)* sqrt(25 - 6 *r^2) + sqrt(6)*r *sqrt(25 - 6*r^2))/(72 );  
                [norm_1, norm_2, norm_u2, error] = Matrix_2d( n,h,dt,tend,X_P,Y_P,X_U,Y_U,unode_x,p1,vi, vip_1, vip_2,vi_1, a2, uip_1,  uip_2, ui_1, ui_2,i,j,norm_1, norm_2,norm_ux2,norm_uy2, norm_u2);
        case 3
                s = (sqrt(25 - 6*r^2)/sqrt(6));
                vi=(1/60)*(60 + 360*a2 +10*r -10* r^2- 3*r^3-10*s+10*r*s+3*r^2*s-10*s^2-3*r*s^2+3*s^3 );
                vi_1=(1/180) * (-720 * a2 + 20 *r + 15* r^2 + 3 *r^3 - 20 *s - 15 *s*r - 3 *r^2 * s + 15 *s^2 + 3* r* s^2 - 3 *s^3);
                vip_1=(1/60) *  (-240*a2 - 20* r + 5 *r^2 + 3* r^3 + 20 *s - 5* r *s - 3* r^2 *s + 5* s^2 + 3 *r *s^2 - 3 *s^3);
                vip_2=(1/180)* (180*a2 + 10 *r - 3* r^3 - 10* s + 3* r^2* s - 3 *r *s^2 + 3* s^3);
                %--------------------------------
                ui_1=(-6 + 12*r - 2 *sqrt(6)* sqrt(25 - 6*r^2) - 3* sqrt(6)*r* sqrt(25 - 6*r^2))/(72 );
                ui_2=(-22 - 12*r +2* sqrt(6)* sqrt(25 - 6*r^2) + sqrt(6)*r* sqrt(25 - 6*r^2))/(72 );
                uip_1=(6 + 12*r - 2* sqrt(6)* sqrt(25 - 6 *r^2) + 3* sqrt(6)*r* sqrt(25 - 6*r^2))/(72 );
                uip_2=(22 - 12*r + 2 *sqrt(6)* sqrt(25 - 6 *r^2) - sqrt(6)*r *sqrt(25 - 6*r^2))/(72 );  
                [norm_1, norm_2, norm_u2, error] = Matrix_2d( n,h,dt,tend,X_P,Y_P,X_U,Y_U,unode_x,p1,vi, vip_1, vip_2,vi_1, a2, uip_1,  uip_2, ui_1, ui_2,i,j,norm_1, norm_2, norm_ux2,norm_uy2, norm_u2);
     end   
end


%norm_2
norm_2(norm_2 > 10000 | isnan(norm_2)) = 10000;
log_norm_2 = log10(norm_2);
%norm_u2
norm_u2(norm_u2 > 10000 | isnan(norm_u2)) = 10000;
log_norm_u2 = log10(norm_u2);


DATA_p=[r_values', log_norm_2];
DATA_u=[r_values', log_norm_u2];

%-----寻找最小值存在位置-------------------------------------------------
min_value_norm_u2 = min(norm_u2(:));  % 找到最小值
min_value_norm_2 = min(norm_2(:));  % 找到最小值
[w, e] = find(norm_u2 == min_value_norm_u2);  % 找到所有对应的 i, j 索引
[k, l] = find(norm_2 == min_value_norm_2);  % 找到所有对应的 k, l 索引
% 输出结果
[w, e] = find(norm_u2 == min_value_norm_u2);  % 找到 norm_u2 最小值对应的所有 i, j 索引
[k, l] = find(norm_2 == min_value_norm_2);    % 找到 norm_2 最小值对应的所有 k, l 索引
% 输出 norm_u2 的最小值及其对应的索引
fprintf('norm_u2 最小值为 %f，对应的索引为:\n', min_value_norm_u2);
for idx = 1:length(w)
    fprintf('i = %d, j = %d\n', w(idx), e(idx));
end
% 输出 norm_2 的最小值及其对应的索引
fprintf('norm_2 最小值为 %f，对应的索引为:\n', min_value_norm_2);
for idx = 1:length(k)
    fprintf('k = %d, l = %d\n', k(idx), l(idx));
end


%-------二维图--用于a提前取定特殊数值时--------------------------------------------------
subplot(1, 2, 1); % 创建一个 1x2 的子图网格，并选择第一个子图
plot(r_values, log_norm_2, 'LineWidth', 1.5, 'MarkerFaceColor', 'k');
xlabel('$m$', 'FontSize', 14, 'Interpreter', 'latex','FontName', 'Times New Roman','FontWeight', 'bold'); 
% 设置 Y 轴标签
ylabel('$\lg\varepsilon_{c,2}$', 'FontSize', 14, 'Interpreter', 'latex','FontName', 'Times New Roman','FontWeight', 'bold'); 
grid on;
set(gca, 'GridLineStyle', '--', 'GridColor', [0.5, 0.5, 0.5], 'GridAlpha', 0.3);
% 调整坐标轴线宽度
%set(gca, 'LineWidth', 1);
% 设置轴标签和刻度字体
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
set(gca, 'Color', [0.9 0.9 0.9]); % 设置背景颜色为浅灰色
%-----------------------------------------------------------------------------------------
subplot(1, 2, 2); % 选择第二个子图
plot(r_values,  log_norm_u2, 'LineWidth', 1.5, 'MarkerFaceColor', 'k');
xlabel('$m$', 'FontSize', 14, 'Interpreter', 'latex','FontName', 'Times New Roman','FontWeight', 'bold'); 
% 设置 Y 轴标签
ylabel('$\lg\varepsilon_{\phi,2}$', 'FontSize', 14, 'Interpreter', 'latex','FontName', 'Times New Roman','FontWeight', 'bold'); 
grid on;
set(gca, 'GridLineStyle', '--', 'GridColor', [0.5, 0.5, 0.5], 'GridAlpha', 0.3);
% 调整坐标轴线宽度
%set(gca, 'LineWidth', 1);
% 设置轴标签和刻度字体
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
set(gca, 'Color', [0.9 0.9 0.9]); % 设置背景颜色为浅灰色

