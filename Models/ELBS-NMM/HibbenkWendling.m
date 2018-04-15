%% Simulation s e t t i n g s
Npart=2; %Number of p a rt s f o r f o u r i e r t ran sfo rm i n c l u d i n g i n t i a l pa rt
Tend=10*Npart ; %Total simu l ati on time
NTST=Tend *10000; %Number of Time St ep s
Nout=5; %Output e v e ry 5 th tim e st e p

deltat=Tend/NTST; %Timestep s i z e

%% Parameter s e t t i n g s
A=5; %Average e x c i t o r y s yn a pt i c gain
B=25; %Average slow i n h i b i t o r y s yn a pt i c gain
G=15; %Average f a s t i n h i b i t o r y s yn a pt i c gain

a=100; %In v e r s e of e x c i t o r y time con stant
b=50; %In v e r s e of slow i n h i b i t o r y time con stant
g=500; %In v e r s e of f a s t i n h i b i t o r y time con stant

C=135; %C onn e cti vit y parameter
C1=C;
C2=0.8*C;
C3=0.25*C;
C4=0.25*C;
C5=0.3*C;
C6=0.1*C;
C7=0.8*C;

pf =90; %Mean input
sd=2; %Standard d e v i at i o n input

%% I n i t i a l c o n d i t i t o n s
x=zeros ( 4 , 1 ) ;
y=zeros ( 4 , 1 ) ;

%% I n i t i a l i s e v a r i a b l e s f o r computation
Im=eye(4) ;

Q1=-deltat * diag ( [ a ^2 , a ^2 ,b ^2 , g ^ 2 ] ) ; %x terms in y0-y3
Q2=Im-2* deltat * diag ( [ a , a , b , g ] ) ; %y terms in y0-y3
Q3=deltat * diag ( [A*a ,A*a ,B*b ,G*g ] ) ; %C*x*sigm terms
fd =[0;A*a* pf /C2 ; 0 ; 0 ] * deltat ; %constant part of input
fs =[0;A*a/C2 ; 0 ; 0 ] * sqrt(deltat)*sd*randn(1,NTST) ; %input noise term

P=[[ 0 , C2 , -C4,-C7 ] ;
[ C1 , 0 , 0 , 0 ] ;
[ C3 , 0 , 0 , 0 ] ;
[ C5,0 , -C6 , 0 ] ] ;

u=P*x ;
uout=zeros ( 4 , ceil(NTST/Nout )+1) ;
uout ( : , 1 )=u ;

xn=zeros ( 4 , 1 ) ;
yn=zeros ( 4 , 1 ) ;

%%

tel =0;
indexplot =2;
for i =1:NTST
xn=x+deltat*y ; %dx_n = y_n
yn=Q1*x + Q2*y + Q3*sigm(u) + fd + fs(:,i); %dy_n = ... + noise

x=xn ;
y=yn ;
u=P*x ;

%Saves u f o r output e v e ry Nout i t e r a t i o n s
tel=tel +1;
if tel==Nout
tel =0;
uout (:,indexplot)=u ;
indexplot=indexplot +1;
end
end


 %% Post p r o c e s s in g

%Plot time s e r i e s
figure ;
plot (0:deltat*Nout:Tend,uout(1,:)) ;
xlim([0 Tend])
set (gca,'YDir','reverse');

% %C a l c u l at e f r e qu en c y spectrum
% for j =1:Npart -1
% [ f , pow]= freqplot(uout(1,floor (NTST* j /( Npart*Nout ) ) : floor (NTST*( j +1) /( Npart *...
% Nout ) ) )-mean( uout ( 1 , floor (NTST* j /( Npart*Nout ) ) : floor (NTST*( j +1) /( Npart *...
% Nout ) ) ) ) ,1/(deltat *Nout ) ) ;
% if j >1
% powtot=powtot+pow ;
% else
% powtot=pow ;
% end
% end
% 
% %Di spla y f r e qu en c y spectrum
% figure ;
% plot(f,powtot/(Npart-1)) ;
% xlim([ 0 5 0 ])