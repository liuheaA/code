%2024.8.29---包含三种情况--condition = 1; % 可以设置为1, 2, 或3   ---周期边界条件
%High Order Compact Block-Centered Finite Difference Schemes for Elliptic  变系数扩散方程--周期边界条件--通式
%and Parabolic Problems 中的算例4
clc;clear;
%------------------------划分网格------------------------------------------------------------
xl=0;xr=1;yl=0;yr=1;tend=1;
n= 20;
h=(xr-xl)/n; 
dt=h^2;
pnode_x=linspace(xl+(h/2),xr-(h/2),n);
pnode_y=linspace(yl+(h/2),yr-(h/2),n);
unode_x=linspace(xl,xr,n+1);
unode_y=linspace(yl,yr,n+1);
[X_P,Y_P]=meshgrid(pnode_x,pnode_y);
[X_U,Y_U]=meshgrid(unode_x,unode_y);
%--------------参数取值--------------------------
dle=0.1;
dale=0.1;
% 局部精细包含8阶点，a-m-误差图
amin=0.0024028361344537815126;
a2_values =((amin-dale*20):dale:(amin+dale*20));
rmin=1.4289915348674004918;
r_values =(rmin-(15*dle)):dle:(rmin+20*dle);
%----------------------------目标变量和通量误差范数--------------------------------------------------
matrix_size = [length(r_values), length(a2_values)];
norm_1 = zeros(matrix_size);                          % 目标变量--存储无穷范数误差
norm_2 = zeros(matrix_size);                          % 目标变量--存储二范数误差  
norm_ux2 = zeros(matrix_size);                        % 通量分量--存储导数分量二范数误差
norm_uy2= zeros(matrix_size);                         % 通量分量--存储导数分量二范数误差
norm_u2= zeros(matrix_size);                          % 通量--存储导数二范数误差
%------------------------------求解方程的初值设定--------------------------------------------------------------
p1=cos(2*pi*X_P).*cos(2*pi*Y_P);   %初始值
p1=p1';                            %转置变成列向量
p1=p1(:);  %该列向量是以行为展开的-符合计算逻辑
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
               [norm_1, norm_2, norm_u2, error] = Matrix_2d( n,h,dt,tend,X_P,Y_P,X_U,Y_U,unode_x,p1,vi, vip_1, vip_2,vi_1, a2, uip_1,  uip_2, ui_1, ui_2,i,j,norm_1, norm_2,norm_ux2,norm_uy2, norm_u2);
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
                [norm_1, norm_2, norm_u2, error] = Matrix_2d( n,h,dt,tend,X_P,Y_P,X_U,Y_U,unode_x,p1,vi, vip_1, vip_2,vi_1, a2, uip_1,  uip_2, ui_1, ui_2,i,j,norm_1, norm_2,norm_ux2,norm_uy2, norm_u2);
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
                [norm_1, norm_2, norm_u2, error] = Matrix_2d( n,h,dt,tend,X_P,Y_P,X_U,Y_U,unode_x,p1,vi, vip_1, vip_2,vi_1, a2, uip_1,  uip_2, ui_1, ui_2,i,j,norm_1, norm_2, norm_ux2,norm_uy2, norm_u2);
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

DATA_p=[X(:),Y(:),log_norm_2(:)];
DATA_u=[X(:),Y(:),log_norm_u2(:)];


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


% ----1-----画图部分----------------------------------------------------
% %norm_2---
subplot(1, 2, 1); % 创建一个 1x2 的子图网格，并选择第一个子图
surf(X, Y, log_norm_2, 'EdgeColor', 'none'); % 绘制高分辨率、无边框的三维表面图
caxis([min(log_norm_2(:)), max(log_norm_2(:))]); % 限制颜色条的范围
colormap(jet(256)); % 使用更细化的颜色映射
shading interp; % 插值着色，增加曲面光滑度
xlabel('$m$', 'FontSize', 14, 'Interpreter', 'latex','FontWeight', 'bold'); 
ylabel('$a_*$', 'FontSize', 14, 'Interpreter', 'latex','FontWeight', 'bold');
zlabel('$\lg\varepsilon_{c,2}$', 'FontSize', 14,'FontName', 'Times New Roman', 'Interpreter', 'latex','FontWeight', 'bold');
set(gca, 'FontName', 'Times New Roman', 'FontSize', 12); % 设置坐标轴字体
view(130, 20); % 重新调整视角
camlight('headlight'); % 添加光源
lighting gouraud; % 使用Gouraud光照法，增加光滑度
alpha(0.8); % 设置透明度为0.8
grid on; % 保持网格
set(gca, 'GridLineStyle', '--', 'GridColor', 'k', 'GridAlpha', 0.6); % 网格线设置为黑色虚线
set(gca, 'Color', [0.9 0.9 0.9]); % 设置背景颜色为浅灰色
% % %---norm_u2-------------------------------------------------------
subplot(1, 2, 2); % 选择第二个子图
surf(X, Y, log_norm_u2, 'EdgeColor', 'none'); % 绘制高分辨率、无边框的三维表面图
caxis([min(log_norm_u2(:)), max(log_norm_u2(:))]); % 限制颜色条的范围
colormap(jet(256)); % 使用更细化的颜色映射
shading interp; % 插值着色，增加曲面光滑度
xlabel('$m$', 'FontSize', 14, 'Interpreter', 'latex','FontWeight', 'bold'); 
ylabel('$a_*$', 'FontSize', 14, 'Interpreter', 'latex','FontWeight', 'bold');
zlabel('$\lg\varepsilon_{\phi,2}$', 'FontSize', 14,'FontName', 'Times New Roman', 'Interpreter', 'latex','FontWeight', 'bold');
set(gca, 'FontName', 'Times New Roman', 'FontSize', 12);  % 设置坐标轴字体
view(130, 20); % 重新调整视角
camlight('headlight'); % 添加光源
lighting gouraud; % 使用Gouraud光照法，增加光滑度
alpha(0.8); % 设置透明度为0.8
grid on; % 保持网格
set(gca, 'GridLineStyle', '--', 'GridColor', 'k', 'GridAlpha', 0.6); % 网格线设置为黑色虚线
set(gca, 'Color', [0.9 0.9 0.9]); % 设置背景颜色为浅灰色
% %-------------------------------------------------------------
% 设置两个子图的总底部标题
% han = axes(gcf, 'Visible', 'off'); % 创建不可见的轴
% han.XLabel.Visible = 'on'; % 使 XLabel 可见
% xlabel(han, 'm=n', 'FontSize', 12, 'FontWeight', 'bold'); % 设置底部标题





