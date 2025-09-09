clear
clear clc;
f1=[0,2.5];
f2=[0,-2.5];
n=1000;
dy=5/n;
E0=1;
xn=5000;
sum=zeros(1,xn);
dan1=zeros(1,xn);
dan2=zeros(1,xn);
bi1=zeros(1,xn);
bi2=zeros(1,xn);
lam=1;
for ii=1:xn
    x=ii*0.1+2.4;
    for i=0:n
        y=-2.5+i*dy;
        E1=E0/sqrt(norm([x,y]-f1));
        E2=E0/sqrt(norm([x,y]-f2));

        dan1(ii)=dan1(ii)+0.5*E1*E1.*([x,y]-f1)./norm([x,y]-f1)*[1;0].*dy;
        dan2(ii)=dan2(ii)+0.5*E2*E2.*([x,y]-f2)./norm([x,y]-f2)*[1;0].*dy;
        sum(ii)=sum(ii)+0.5*E1*E2*cos(2*pi/lam*(norm([x,y]-f1)-norm([x,y]-f2)))*((([x,y]-f1)./norm([x,y]-f1))+(([x,y]-f2)./norm([x,y]-f2)))*[1;0].*dy;
    end
    bi1(ii)=(sum(ii)+dan1(ii)+dan2(ii))/(dan1(ii)+dan2(ii));
    bi2(ii)=(dan1(ii)+dan2(ii)-sum(ii))/(dan1(ii)+dan2(ii));
end

x_len=0:0.1:((xn-1)*0.1);
figure ;
plot(x_len, bi1, 'LineWidth', 1);
xlabel('Normalized Distance, d/\lambda', 'FontSize', 14);
ylabel('Energy Abnormal Factor, \beta', 'FontSize', 14);
title('Energy Abnormal Factor vs. Normalized Distance', 'FontSize', 14);
grid on;
set(gca, 'FontSize', 11); 
exportgraphics(gcf, 'case_1.png', 'Resolution', 300);


figure;
plot(x_len, bi2, 'LineWidth', 1);
xlabel('Normalized Distance, d/\lambda', 'FontSize', 14);
ylabel('Energy Abnormal Factor, \beta', 'FontSize', 14);
title('Energy Abnormal Factor vs. Normalized Distance', 'FontSize', 14);
grid on;
set(gca, 'FontSize', 11); 
exportgraphics(gcf, 'case_2.png', 'Resolution', 300);