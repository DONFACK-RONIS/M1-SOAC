%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Christophe Ronis ADJE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Create a test variable and save it in ASCII file:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%test0(:,1)= [1:10];
% test0(:,2)=-[1:10];
% save('OUTPUT/numlab_psi.dat','-ascii','test0')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Read this ASCII file: 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear all; clc; close all;

%%
psi=load('OUTPUT/numlab_psi.dat');
trapeze=load('OUTPUT/numlab_phi_TP.dat');
forward=load('OUTPUT/numlab_phi_forward.dat');
backward=load('OUTPUT/numlab_phi_backward.dat');
RK3=load('OUTPUT/numlab_phi_RK3.dat');
LF=load('OUTPUT/numlab_phi_LF.dat');
Euror_abs_real_FW=abs(psi(:,2)-forward(:,2));
Euror_abs_im_FW=abs(psi(:,3)-forward(:,3));
dt=1;
temps=psi(2:length(psi),1)*dt;

%%
for it=1:length(forward)
    forwardc(it)=forward(it,2)+i*forward(it,3);
    backwardc(it)=backward(it,2)+i*backward(it,3);
    trapezec(it)=trapeze(it,2)+i*trapeze(it,3);
    RK3c(it)=RK3(it,2)+i*RK3(it,3);
    psic(it)=psi(it,2)+i*psi(it,3);
    LFc(it)=LF(it,2)+i*LF(it,3);
end
for n=1:length(forward)-1
    lambda_forward(n)=forwardc(n+1)./forwardc(n);
    lambda_backward(n)=backwardc(n+1)./backwardc(n);
    lambda_trapeze(n)=trapezec(n+1)./trapezec(n);
    lambda_RK3(n)=RK3c(n+1)./RK3c(n);
    lambda_psi(n)=psic(n+1)./psic(n);
    lambda_LF(n)=LFc(n+1)./LFc(n);
end    
fprintf('%.16f\n',lambda_forward)
%% 
for j=1:length(psi)-1
   err_ampli_FW(j)=(abs(lambda_psi(j))-abs(lambda_forward(j)))/abs(lambda_psi(j))
   err_phase_FW(j)=(angle(lambda_psi(j))-angle(lambda_forward(j)))/angle(lambda_psi(j))
   err_ampli_BW(j)=(abs(lambda_psi(j))-abs(lambda_backward(j)))/abs(lambda_psi(j))
   err_phase_BW(j)=(angle(lambda_psi(j))-angle(lambda_backward(j)))/angle(lambda_psi(j))
   err_ampli_TP(j)=(abs(lambda_psi(j))-abs( lambda_trapeze(j)))/abs(lambda_psi(j))
   err_phase_TP(j)=(angle(lambda_psi(j))-angle( lambda_trapeze(j)))/angle(lambda_psi(j))
   err_ampli_RK3(j)=(abs(lambda_psi(j))-abs(lambda_RK3(j)))/abs(lambda_psi(j))
   err_phase_RK3(j)=(angle(lambda_psi(j))-angle(lambda_RK3(j)))/angle(lambda_psi(j))
   err_ampli_LF(j)=(abs(lambda_psi(j))-abs(lambda_LF(j)))/abs(lambda_psi(j))
   err_phase_LF(j)=(angle(lambda_psi(j))-angle( lambda_LF(j)))/angle(lambda_psi(j))
   
end
%%
 
figure(1)

subplot(3,3,1)
plot(real(psic),'b')
hold on 
plot(imag(psic),'b-')
hold on
plot(real(forwardc),'r')
hold on 
plot(imag(forwardc),'r-','linewidth',2)
%ylabel('Solution ')
legend('Partie reelle  exacte','Partie imaginaire  exacte','Partie reelle approchee FW','Partie imaginaire  approchee FW')
hold off
grid on
grid minor
box on
subplot(3,3,2)
plot(temps,err_ampli_FW,'y+-')
legend('Eurreur amplication FW')
subplot(3,3,3)
plot(temps,err_phase_FW,'r-')
legend('Eurreur de phase FW')
hold off
subplot(3,3,4)
plot(real(psic),'b')
hold on 
plot(imag(psic),'b-')
hold on
plot(real(backwardc),'r')
hold on 
plot(imag(backwardc),'r-','linewidth',2)
%ylabel('Solution ')
legend('Partie reelle  exacte','Partie imaginaire  exacte','Partie reelle approchee BW','Partie imaginaire  approchee BW')
hold off
subplot(3,3,5)
plot(temps,err_ampli_BW,'y+-')
legend('Eurreur amplication BW')
subplot(3,3,6)
plot(temps,err_phase_BW,'r-')
legend('Eurreur de phase BW')


hold off
subplot(3,3,7)
plot(real(psic),'b')
hold on 
plot(imag(psic),'b-')
hold on
plot(real(LFc),'r')
hold on 
plot(imag(LFc),'r-','linewidth',2)
%ylabel('Solution ')
legend('Partie reelle  exacte','Partie imaginaire  exacte','Partie reelle approchee LF','Partie imaginaire  approchee LF')
hold off
subplot(3,3,8)
plot(temps,err_ampli_LF,'y+-')
legend('Eurreur amplication LF')
subplot(3,3,9)
plot(temps,err_phase_LF,'r-')
legend('Eurreur de phase LF')
figure(2)

subplot(2,3,1)
plot(real(psic),'b')
hold on 
plot(imag(psic),'b-')
hold on
plot(real(RK3c),'r--')
hold on 
plot(imag(RK3c),'r--','linewidth',2)
%ylabel('Solution ')
legend('Partie reelle  exacte','Partie imaginaire  exacte','Partie reelle approchee RK3','Partie imaginaire  approchee BK3')
hold off
grid on
grid minor
box on
subplot(2,3,2)
plot(temps,err_ampli_RK3,'y+-')
legend('Eurreur amplication RK3')
subplot(2,3,3)
plot(temps,err_phase_RK3,'r-')
legend('Eurreur de phase RK3')
hold off
subplot(2,3,4)
plot(real(psic),'b')
hold on 
plot(imag(psic),'b-')
hold on
plot(real(trapezec),'r--')
hold on 
plot(imag(trapezec),'r--','linewidth',2)
%ylabel('Solution ')
legend('Partie reelle  exacte','Partie imaginaire  exacte','Partie reelle approchee TP','Partie imaginaire  approchee TP')
hold off
subplot(2,3,5)
plot(temps,err_ampli_BW,'y+-')
legend('Eurreur amplication TP')
subplot(2,3,6)
plot(temps,err_phase_BW,'r-')
legend('Eurreur de phase TP')

