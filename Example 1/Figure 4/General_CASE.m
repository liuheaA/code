%2024.7.21---包含三种情况--condition = 1; % 可以设置为1, 2, 或3
%精确解：e^t*cos(pi*x)+1   ;  a(x)=sin(pi*x)+2  ; 变系数扩散方程--周期边界条件--通式
%在画图上---由于norm的数值上下差距太大--所以将其化为-log（norm） -- 纵轴为数量级大小
clc;clear;
close all
%------------------------划分网格---------------------------------------------------------
xl=0;xr=2;tend=1;
n= 40;
h=(xr-xl)/n; 
dt=h^2;
pnode=linspace(xl+(h/2),xr-(h/2),n);                 %中心点
unode=linspace(xl,xr,n+1);                           %正常节点
%-------------------通式参数取值范围---------------------------------------------------------
dle=0.1;
dale=0.1;
% 局部精细包含8阶点，a-m-误差图
amin=0.0024028361344537815126;
a2_values =((amin-dale*20):dale:(amin+dale*20));
rmin=1.4289915348674004918;
r_values =(rmin-(15*dle)):dle:(rmin+20*dle);
%----------------------------目标变量和通量误差范数--------------------------------------------------
matrix_size = [length(r_values), length(a2_values)];
norm_2 = zeros(matrix_size);                          % 目标变量--存储无穷范数误差
norm_2 = zeros(matrix_size);                          % 目标变量--存储二范数误差
norm_u1 = zeros(matrix_size);                         % 通量--存储导数无穷范数误差
norm_u2 = zeros(matrix_size);                         % 通量--存储导数二范数误差

%------------------------------求解方程的初值设定--------------------------------------------------------------
p1=cos(pi*pnode)+1;   %初始值
p1=p1';             %转置变成列向量
%--------------------------------------------精确解----放到子函数里，因为需要t（end）---------------------------------------------------------------
% p_exact = exp(t(end)) .* cos(pi * pnode');          %最后一个时间层上的精确解---时间层不是tend而是t(end)
% u_exact = -pi * exp(t(end))* sin(pi * unode(2:end)').*(sin(pi*unode(2:end)')+2 );   %通量的最后一个时间层上的精确解
%-----------------------------通式选取----------------------------------------------------------------------------
condition = 1; % 可以设置为1, 2, 或 3 --- 对应着3种 case
%-----------------------------------------------------------------------------------------------------------------        
      % 循环遍历参数
for i = 1:length(r_values)
    r = r_values(i);
    % 根据条件设置s的值和公式结构
    switch condition
        case 1
           for j = 1:length(a2_values)
               a2 = a2_values(j);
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
            end
         case 2
            for j = 1:length(a2_values)
                a2 = a2_values(j);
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
            end
        case 3
            for j = 1:length(a2_values)
                a2 = a2_values(j);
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
end


[X, Y] = meshgrid(r_values, a2_values);
%norm_2
norm_2(norm_2 > 10000 | isnan(norm_2)) = 10000;
log_norm_2 = log10(norm_2);
%norm_u2
norm_u2(norm_u2 > 10000 | isnan(norm_u2)) = 10000;
log_norm_u2 = log10(norm_u2);

X=X';Y=Y';  %Z转置为了和log_norm_2匹配上
%-------这部分是去表明4阶格式中满足那个二次函数

%--------------------------------------------------------------
% 获取矩阵的大小
[col_count, ~] = size(log_norm_2);

% 初始化存储每列的最小值坐标
min_X_p = zeros(1, col_count);
min_Y_p = zeros(1, col_count);
min_X_u = zeros(1, col_count);
min_Y_u = zeros(1, col_count);

% 遍历每一列，找到最小值的位置并提取对应的坐标
for j = 1:col_count
    [~, row_index_p] = min(log_norm_2(j,:)); % 找到每列的最小值的行索引
    min_X_p(j) = X(j,row_index_p); % 获取对应的 X 坐标
    min_Y_p(j) = Y(j,row_index_p); % 获取对应的 Y 坐标
end
figure;
subplot(1, 2, 1)
% 绘制二维散点图  r=r_values' min_Y=min_Y'
scatter(r_values, min_Y_p, 'filled')
xlabel('X 坐标')
ylabel('Y 坐标')
title('底部轮廓线的二维散点图与 a2 的曲线-c')
grid on
hold on % 保持当前图，不清除，允许叠加绘图

% 根据公式计算 a2 的值      r1=rr';   a4=aa';
rr=linspace(min(r_values),max(r_values), 20);   
aa = -3/640 +rr .^2 / 288;

% 在同一图中绘制 a2 对 r_values 的曲线
plot(rr, aa, 'LineWidth', 2)
legend('散点图 (min\_Y)', 'a2 曲线')

% 释放 hold
hold off


%-----------------------------------------------
% 遍历每一列，找到最小值的位置并提取对应的坐标
for j = 1:col_count
    [~, row_index_u] = min(log_norm_u2(j,:)); % 找到每列的最小值的行索引
    min_X_u(j) = X(j,row_index_u); % 获取对应的 X 坐标
    min_Y_u(j) = Y(j,row_index_u); % 获取对应的 Y 坐标
end
subplot(1, 2, 2)
% 绘制二维散点图  r=r_values' min_Y_u=min_Y_u'
scatter(r_values, min_Y_u, 'filled')
xlabel('X 坐标')
ylabel('Y 坐标')
title('底部轮廓线的二维散点图与 a2 的曲线-u')
grid on
hold on % 保持当前图，不清除，允许叠加绘图


% 根据公式计算 a2 的值      r1=rr';   a4=aa';
rr=linspace(min(r_values),max(r_values), 20);   
aa = -3/640 +rr .^2 / 288;

% 在同一图中绘制 a2 对 r_values 的曲线
plot(rr, aa, 'LineWidth', 2)
legend('散点图 (min\_Y)', 'a2 曲线')

% 释放 hold
hold off



DATA_p=[X(:),Y(:),log_norm_2(:)];
DATA_u=[X(:),Y(:),log_norm_u2(:)];



%-----寻找最小值存在位置-------------------------------------------------
min_value_norm_u2 = min(norm_u2(:));  % 找到最小值
min_value_norm_2 = min(norm_2(:));  % 找到最小值
min_value_norm_u1 = min(norm_u1(:));  % 找到最小值
min_value_norm_1 = min(norm_1(:));  % 找到最小值
[w, e] = find(norm_u2 == min_value_norm_u2);  %  找到 norm_u2 最小值对应的所有 i, j 索引
[k, l] = find(norm_2 == min_value_norm_2);  % 找到 norm_2 最小值对应的所有 k, l 索引
fprintf('norm_u2 最小值为 %f，对应的索引即参数取值为:\n', min_value_norm_u2);
%输出最小值的对应的索引---如果是对称的，应该分别有两组索引，没有显式两组是
%因为小数点后9位数都一样，但是第10位不一样，还存在大小关系比较，于是取了最小值-只有一组索引。
for idx = 1:length(w)
    fprintf('i = %d, j = %d\n', w(idx), e(idx));
    fprintf('m = %d, a = %d\n', r_values(w(idx)),a2_values( e(idx)));
end  
% 输出 norm_2 的最小值及其对应的索引
fprintf('norm_2 最小值为 %f，对应的索引及参数取值为:\n', min_value_norm_2);
for idx = 1:length(k)
    fprintf('k = %d, l = %d\n', k(idx), l(idx));
    fprintf('m = %d, a = %d\n', r_values(k(idx)),a2_values(l(idx)));
end


% ----1-----画图部分----------------------------------------------------
% norm_2---
subplot(1, 2, 1); % 创建一个 1x2 的子图网格，并选择第一个子图
% surf(X', Y', log_norm_2, 'EdgeColor', 'none'); % 绘制高分辨率、无边框的三维表面图
surf(X, Y, log_norm_2); % 绘制高分辨率、无边框的三维表面图
caxis([min(log_norm_2(:)), max(log_norm_2(:))]); % 限制颜色条的范围
% surf(X', Y', norm_2, 'EdgeColor', 'none'); % 绘制高分辨率、无边框的三维表面图
% caxis([min(norm_2(:)), max(norm_2(:))]); % 限制颜色条的范围
% colormap(jet(256)); % 使用更细化的颜色映射
% shading interp; % 插值着色，增加曲面光滑度
xlabel('$m$', 'FontSize', 14, 'Interpreter', 'latex','FontWeight', 'bold'); 
ylabel('$a_*$', 'FontSize', 14, 'Interpreter', 'latex','FontWeight', 'bold');
zlabel('$\lg\varepsilon_{c,2}$', 'FontSize', 14,'FontName', 'Times New Roman', 'Interpreter', 'latex','FontWeight', 'bold');
set(gca, 'FontName', 'Times New Roman', 'FontSize', 12); % 设置坐标轴字体
view(120, 30); % 重新调整视角
% camlight('headlight'); % 添加光源
% lighting gouraud; % 使用Gouraud光照法，增加光滑度
% alpha(0.8); % 设置透明度为0.8
grid on; % 保持网格
set(gca, 'GridLineStyle', '--', 'GridColor', 'k', 'GridAlpha', 0.6); % 网格线设置为黑色虚线
set(gca, 'Color', [0.9 0.9 0.9]); % 设置背景颜色为浅灰色
%-----------------------------------


% % %---norm_u2-------------------------------------------------------
subplot(1, 2, 2); % 选择第二个子图
surf(X, Y, log_norm_u2, 'EdgeColor', 'none'); % 绘制高分辨率、无边框的三维表面图
caxis([min(log_norm_u2(:)), max(log_norm_u2(:))]); % 限制颜色条的范围
% surf(X', Y', norm_u2, 'EdgeColor', 'none'); % 绘制高分辨率、无边框的三维表面图
% caxis([min(norm_u2(:)), max(norm_u2(:))]); % 限制颜色条的范围
colormap(jet(256)); % 使用更细化的颜色映射
shading interp; % 插值着色，增加曲面光滑度
xlabel('$m$', 'FontSize', 14, 'Interpreter', 'latex','FontWeight', 'bold'); 
ylabel('$a_*$', 'FontSize', 14, 'Interpreter', 'latex','FontWeight', 'bold');
zlabel('$\lg\varepsilon_{\phi,2}$', 'FontSize', 14,'FontName', 'Times New Roman', 'Interpreter', 'latex','FontWeight', 'bold');
set(gca, 'FontName', 'Times New Roman', 'FontSize', 12);  % 设置坐标轴字体
view(120, 30); % 重新调整视角
camlight('headlight'); % 添加光源
lighting gouraud; % 使用Gouraud光照法，增加光滑度
alpha(0.8); % 设置透明度为0.8
grid on; % 保持网格
set(gca, 'GridLineStyle', '--', 'GridColor', 'k', 'GridAlpha', 0.6); % 网格线设置为黑色虚线
set(gca, 'Color', [0.9 0.9 0.9]); % 设置背景颜色为浅灰色


