function  [norm_l, norm_2, norm_ul, norm_u2, error, error_u] = Matrix_error_norm( n,h,dt,tend,unode,pnode,p1,vi, vip_1, vip_2,vi_1, a2, uip_1,  uip_2, ui_1, ui_2,i,j,norm_l, norm_2, norm_ul, norm_u2)
%------------------------------------------数值解存放----------------------------------------------
re={};     % 储存数值解的元胞盒子
re{end+1}=p1;  %初始值先放进去
%---------------------构造矩阵------------------------------------------------------------------------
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
 %-----------------------------第一个式子中的deta--------------------------------------------------------
            Deta1_main = uip_1 * ones(n, 1); % 主对角线
            Deta1_upper =  uip_2 *ones(n-1, 1); % 上方第一对角线
            Deta1_lower1 = ui_1 * ones(n-1, 1); % 下方第一对角线
            Deta1_lower2 = ui_2 * ones(n-2, 1); % 下方第二对角线
            Deta_1 = diag(Deta1_main) + diag(Deta1_lower1, -1) + diag(Deta1_upper, 1) + diag(Deta1_lower2, -2);
 %----------- 设置特定的矩阵元素
            Deta_1(1,end)=ui_1;
            Deta_1(1,end-1)=ui_2;
            Deta_1(2,end)=ui_2;                     
            Deta_1(end,1)=uip_2;
            Deta_1 =  Deta_1/(h);
%------------------------------------第二个式子deta构造-----------------------------------------------
           Deta2_main = ui_1 * ones(n, 1); % 主对角线
           Deta2_upper1 =uip_1 * ones(n-1, 1); % 上方第一对角线
           Deta2_lower = ui_2 * ones(n-1, 1); % 下方第一对角线
           Deta2_upper2 = uip_2 * ones(n-2, 1); % 上方第二对角线
           Deta_2 = diag(Deta2_main) +  diag(Deta2_lower, -1) +  diag(Deta2_upper1, 1) + diag(Deta2_upper2, 2);
% ------设置特定的矩阵元素
           Deta_2(1, end) = ui_2;
           Deta_2(end-1, 1) = uip_2;
           Deta_2(end, 1) = uip_1;
           Deta_2(end, 2) = uip_2;
           Deta_2 = (1 / h) * Deta_2;
%---------------------------a(x)-------------------------------------------
           a_x =sin(pi*unode(2:end))+2; 
           a_x=diag(a_x);    %从3/2 开始的
 %--------------------------------------------------------------------------
  %     %p(n+1)的系数矩阵
           M=(1/dt) * A_x  - (1/2) * Deta_1 * a_x * inv(A_x) * Deta_2 ;
  %     %p(n)的系数矩阵
           N=(1/dt) * A_x  + (1/2) * Deta_1 * a_x * inv(A_x) * Deta_2 ; 
 %----------------------------------计算数值解--误差范数-------------------------------------------------------------------------
      t=0;
           while t(end)<tend
                 t(end+1)=t(end)+dt;
                 F=exp(t(end)-dt/2) * pi^2*sin(pi*pnode).*cos(pi*pnode)+ exp(t(end)-dt/2) *(sin(pi*pnode)+2).*( pi^2* cos(pi*pnode))+... 
                   exp(t(end)-dt/2) *(cos(pi*pnode));
                 pnew=M\(N * re{end}+ A_x * F');
                 re{end+1}=pnew;  
           end
                 p_exact = exp(t(end)) .* cos(pi * pnode')+1;          %最后一个时间层上的精确解---时间层不是tend而是t(end)
                 error = (re{end}- p_exact);                         %最后一个时间层上数值解与精确解之间的误差
                 norm_l(i,j) = max(error);                          %i,j需要传入，保持与主函数一样  %最后一个时间层上误差的无穷范数
                 norm_2(i,j) = sqrt(h) * norm(error,2) ;             %最后一个时间层上误差的二范数 
                                   %计算导数--通量
                 u_end = a_x * inv(A_x) * Deta_2 * re{end};          %通量最后时间层上的数值解
                 u_exact = -pi * exp(t(end))* sin(pi * unode(2:end)').*(sin(pi*unode(2:end)')+2 );   %通量的最后一个时间层上的精确解
                 error_u = (u_end- u_exact);
                 norm_ul(i,j) = max(error_u); 
                 norm_u2(i,j) = sqrt(h) * norm(error_u,2) ;     
end