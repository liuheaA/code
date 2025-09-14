function  [norm_1, norm_2, norm_u2, error] = Matrix_2d( n,h,dt,tend,X_P,Y_P,X_U,Y_U,unode_x,p1,vi, vip_1, vip_2,vi_1, a2, uip_1,  uip_2, ui_1, ui_2,i,j,norm_1, norm_2, norm_ux2,norm_uy2, norm_u2)
%------------------------------------------数值解存放----------------------------------------------
re_num={};     % 储存数值解的元胞盒子
re_num{end+1}=p1;  %初始值先放进去     
F=zeros(n*n,1);
%---------------------构造矩阵------------------------------------------------------------------------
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
 %--------------------------------------------------------------------------------------------------------------------
           Deta2_main = ui_1 * ones(n, 1); % 主对角线
           Deta2_upper1 =uip_1 * ones(n-1, 1); % 上方第一对角线
           Deta2_lower = ui_2 * ones(n-1, 1); % 下方第一对角线
           Deta2_upper2 = uip_2 * ones(n-2, 1); % 上方第二对角线
           Deta_part = diag(Deta2_main) +  diag(Deta2_lower, -1) +  diag(Deta2_upper1, 1) + diag(Deta2_upper2, 2);
% ------设置特定的矩阵元素
           Deta_part(1, end) = ui_2;
           Deta_part(end-1, 1) = uip_2;
           Deta_part(end, 1) = uip_1;
           Deta_part(end, 2) = uip_2;                        %第2,3个式子的的德塔构造 —— 大德塔
           Deta_part = (1 / h) * Deta_part;  
%-----------------------------------------------------------------------------------------------------------------------
   Deta_x=kron(unit,Deta_part);   %Deta_x算子构造
    %%%命令窗口进行显式检验
%     disp(full(Deta_x));    
%-----------------------------------------------------------------------------------------------------------------------
    Deta_y=kron(Deta_part,unit);   %Deta_y算子构造
    %%%命令窗口进行显式检验
%     disp(full(Deta_y));   
%-------------------------------------新加的---------------------------------------------------------------------------
            Deta1_main = uip_1 * ones(n, 1); % 主对角线
            Deta1_upper =  uip_2 *ones(n-1, 1); % 上方第一对角线
            Deta1_lower1 = ui_1 * ones(n-1, 1); % 下方第一对角线
            Deta1_lower2 = ui_2 * ones(n-2, 1); % 下方第二对角线
            Deta_1_part = diag(Deta1_main) + diag(Deta1_lower1, -1) + diag(Deta1_upper, 1) + diag(Deta1_lower2, -2);
 %----------- 设置特定的矩阵元素
            Deta_1_part(1,end)=ui_1;
            Deta_1_part(1,end-1)=ui_2;
            Deta_1_part(2,end)=ui_2;                     %第1个式子的的德塔构造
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
     norm_1(i,j) = max(error);                          %i,j需要传入，保持与主函数一样  %最后一个时间层上误差的无穷范数
     norm_2(i,j) = sqrt(h^2).*norm(error,2) ;             %最后一个时间层上误差的二范数 ,%最后一个时间层上误差的二范数  %因为二维乘以两个根号h，sqrt(h^2)= h

   %计算导数--通量     
     ux_exact = (2 + cos(2*pi.*X_U(2:end,2:end))).*(2*pi*exp(t(end)).*sin(2*pi*X_U(2:end,2:end)).*cos(2*pi*Y_P)) ;     %通量的最后一个时间层上的精确解
     ux_end = -a_x * inv(A_x) * Deta_x * re_num{end};
     ux_exact=ux_exact';
     ux_exact=ux_exact(:);
     error_ux=abs(ux_exact-ux_end(:));                        %最后一个时间层上误差的绝对值
     norm_ux2(i,j) = sqrt(h^2).*norm(error_ux,2) ;     %最后一个时间层上误差的二范数  %因为二维乘以两个根号h，sqrt(h^2)= h

     uy_exact =(2 + cos(2*pi.*Y_U(2:end,2:end))).*(2*pi*exp(t(end)).*cos(2*pi * X_P).* sin(2*pi*Y_U(2:end,2:end)))   ;                 %最后一个时间层上的精确解
     uy_end = -a_y * inv(A_y) * Deta_y * re_num{end};
     uy_exact=uy_exact';
     uy_exact=uy_exact(:);
     error_uy=abs(uy_exact-uy_end(:));                        %最后一个时间层上误差的绝对值
     norm_uy2(i,j) = sqrt(h^2).*norm(error_uy,2) ;     %最后一个时间层上误差的二范数  %因为二维乘以两个根号h，sqrt(h^2)= h
     norm_u2(i,j)=sqrt(  norm_ux2(i,j)^2 + norm_uy2(i,j) ^2  ); 
  
end
