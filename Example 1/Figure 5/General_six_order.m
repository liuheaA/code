%2024.7.21---包含三种情况--condition = 1; % 可以设置为1, 2,
%或3---主要针对于六阶数值格式通式---图像是二维的
%精确解：e^t*cos(pi*x)+1   ;  a(x)=sin(pi*x)+2  ; 变系数扩散方程--周期边界条件--通式
%在画图上---由于norm的数值上下差距太大--所以将其化为-log（norm） -- 纵轴为数量级大小
clc;clear;
close all
%------------------------划分网格---------------------------------------------------------
xl=0;xr=2;tend=1;
n= 40;
h=(xr-xl)/n; 
dt=h^3;
pnode=linspace(xl+(h/2),xr-(h/2),n);                 %中心点
unode=linspace(xl,xr,n+1);                           %正常节点
%-------------------通式参数取值范围---------------------------------------------------------
dle=0.1;
rmin=1.4289915348674004918;
r_values =(rmin-(15*dle)):dle:(rmin+20*dle);
%----------------------------目标变量和通量误差范数--------------------------------------------------
matrix_size = [length(r_values), 1];
norm_2 = zeros(matrix_size);                          % 目标变量--存储无穷范数误差
norm_2 = zeros(matrix_size);                          % 目标变量--存储二范数误差
norm_u1 = zeros(matrix_size);                         % 通量--存储导数无穷范数误差
norm_u2 = zeros(matrix_size);                         % 通量--存储导数二范数误差

%------------------------------求解方程的初值设定--------------------------------------------------------------
p1=cos(pi*pnode)+1;   %初始值
p1=p1';             %转置变成列向量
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
               [norm_1, norm_2, norm_u1, norm_u2,error,error_u] = Matrix_error_norm( n,h,dt,tend,unode,pnode,p1,vi, vip_1, vip_2,vi_1, a2, uip_1,  uip_2, ui_1, ui_2,i,j,norm_2, norm_2, norm_u1, norm_u2);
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
                [norm_1, norm_2, norm_u1, norm_u2,error,error_u] = Matrix_error_norm( n,h,dt,tend,unode,pnode,p1,vi, vip_1, vip_2,vi_1, a2, uip_1,  uip_2, ui_1, ui_2,i,j,norm_2, norm_2, norm_u1, norm_u2);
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
                [norm_1, norm_2, norm_u1, norm_u2,error,error_u] = Matrix_error_norm( n,h,dt,tend,unode,pnode,p1,vi, vip_1, vip_2,vi_1, a2, uip_1,  uip_2, ui_1, ui_2,i,j,norm_2, norm_2, norm_u1, norm_u2);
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
min_value_norm_u1 = min(norm_u1(:));  % 找到最小值
min_value_norm_1 = min(norm_1(:));  % 找到最小值
[w] = find(norm_u2 == min_value_norm_u2);  %  找到 norm_u2 最小值对应的所有 i, j 索引
[k] = find(norm_2 == min_value_norm_2);  % 找到 norm_2 最小值对应的所有 k, l 索引
% fprintf('norm_u2 最小值为 %f，对应的索引即参数取值为:\n', min_value_norm_u2);
%输出最小值的对应的索引---如果是对称的，应该分别有两组索引，没有显式两组是
%因为小数点后9位数都一样，但是第10位不一样，还存在大小关系比较，于是取了最小值-只有一组索引。
for idx = 1:length(w)
    fprintf('i = %d\n', w(idx));
    fprintf('m = %d\n', r_values(w(idx)));
end  
% 输出 norm_2 的最小值及其对应的索引
fprintf('norm_2 最小值为 %f，对应的索引及参数取值为:\n', min_value_norm_2);
for idx = 1:length(k)
    fprintf('k = %d\n', k(idx));
    fprintf('m = %d\n', r_values(k(idx)));
end

%-------二维图--用于a提前取定特殊数值时--------------------------------------------------
subplot(1, 2, 1); % 创建一个 1x2 的子图网格，并选择第一个子图
% plot(r_values, norm_2, 'LineWidth', 1.5, 'MarkerFaceColor', 'k');
plot(r_values, log_norm_2, 'LineWidth', 1.5, 'MarkerFaceColor', 'k');
xlabel('$m$', 'FontSize', 14, 'Interpreter', 'latex','FontName', 'Times New Roman','FontWeight', 'bold'); 
% 设置 Y 轴标签
ylabel('$\varepsilon_{c,2}$', 'FontSize', 14, 'Interpreter', 'latex','FontName', 'Times New Roman','FontWeight', 'bold'); 
grid on;
set(gca, 'GridLineStyle', '--', 'GridColor', [0.5, 0.5, 0.5], 'GridAlpha', 0.3);
% 调整坐标轴线宽度
%set(gca, 'LineWidth', 1);
% 设置轴标签和刻度字体
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
set(gca, 'Color', [0.9 0.9 0.9]); % 设置背景颜色为浅灰色
%-----------------------------------------------------------------------------------------
subplot(1, 2, 2); % 选择第二个子图
% plot(r_values, norm_u2, 'LineWidth', 1.5, 'MarkerFaceColor', 'k');
plot(r_values, log_norm_u2, 'LineWidth', 1.5, 'MarkerFaceColor', 'k');
xlabel('$m$', 'FontSize', 14, 'Interpreter', 'latex','FontName', 'Times New Roman','FontWeight', 'bold'); 
% 设置 Y 轴标签
ylabel('$\varepsilon_{\phi,2}$', 'FontSize', 14, 'Interpreter', 'latex','FontName', 'Times New Roman','FontWeight', 'bold'); 
grid on;
set(gca, 'GridLineStyle', '--', 'GridColor', [0.5, 0.5, 0.5], 'GridAlpha', 0.3);
% 调整坐标轴线宽度
%set(gca, 'LineWidth', 1);
% 设置轴标签和刻度字体
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
set(gca, 'Color', [0.9 0.9 0.9]); % 设置背景颜色为浅灰色

