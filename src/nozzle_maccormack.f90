!-----------------------------------------------------------------------
! Quasi-1D compressible nozzle flow - MacCormack scheme
!
! This cleaned solver preserves the original educational MacCormack
! predictor-corrector formulation for inviscid quasi-one-dimensional
! nozzle flow through A(x)=1+2.2(x-1.5)^2.
!
! Author: Mohammad Shahid
!-----------------------------------------------------------------------
program nozzle_maccormack
implicit none

integer                         :: i,nstep,it
integer, parameter              :: maxstep=1400,gsmax=10000,nX=31
double precision                :: dx,invdx,dt=1e-3
double precision,dimension(nx) ::drobardt,dvbardt,dTbardt,drodblbardt,dvdblbardt,dTdblbardt,drodtavg,dvdtavg,dTdtavg,x
double precision,dimension(nx) ::p,T,e,v,ro,Area,lnA,robar,vbar,Tbar,invrobar,invro,invv,dt1,velsound
double precision                :: time,tmp,sumav,sumnor
double precision,parameter      :: errorstop=1E-6,CFL=0.5d0,Y=1.40d0,invY=1.0d0/Y
                  logical       :: SHOCK=.false.

!***************************mesh generation*************************************
x(1)  = 0.0d0
x(nx) = 3.0d0
dx    = x(nx)/dble(nx-1)
invdx = 1.0d0/dx

do i = 1,nx-1
x(i+1) = x(i) + dx
end do

do i=1,nX
Area(i)=1+(2.2*(x(i)-1.50d0)**2.0d0)
lnA(i)=log(Area(i))
enddo

!********************initial condition******************************************
time        = 0.0d0
!v(2:nx-1)  = 0.1d0
!ro(2:nx-1) = 0.1d0
!T(2:nx-1)  = 0.1d0
do i=2,nx-1
ro(i) = 1-(0.3146d0*x(i))
T(i)  = 1-(0.2314d0*x(i))
v(i)  = (0.10d0+1.09*x(i))*sqrt(T(i))
end do
!time loop begins
nstep=0
do while( nstep < maxstep)
  nstep  = nstep + 1
  time   = time + dt 


!*****************************boundary conditions********************************=

!subsonic inlet
ro(1)    = 1.0d0
T(1)     = 1.0d0
v(1)     = 2.0d0*v(2)-v(3)
p(1)     = ro(1) * T(1)
e(1)     = T(1)
invro(1) =1.0d0/ro(1)

   if (SHOCK) then
!subsonic exit
v(nx)    = 2.0d0 * v(nx-1) -v(nx-2)
ro(nx)   = 0.60d0
T(nx)    = 2.0d0 * T(nx-1) -T(nx-2)
p(nX)    = ro(nX)* T(nX)
e(nX)    = T(nX)
invro(nx)= 1.0d0/ro(nx)
        else
!supersonic exit
v(nx)    = 2.0d0 * v(nx-1) -v(nx-2)
ro(nx)   = 2.0d0 *ro(nx-1)-ro(nx-2)
T(nx)    = 2.0d0 * T(nx-1) -T(nx-2)
p(nX)    = ro(nX)* T(nX)
e(nX)    = T(nX)
invro(nx)= 1.0d0/ro(nx)

        endif


 do  i = 2,nx-1
invro(i)=1.0d0/ro(i)

!***********************predictor step******************************************

drobardt(i)= -(ro(i)*((v(i+1)-v(i))/dx)) - (ro(i)*v(i)*((lnA(i+1)-lnA(i))/dx)) - (v(i)*((ro(i+1)-ro(i))/dx))
dvbardt(i) = -(v(i)*((v(i+1)-v(i))/dx))  - (invY*((T(i+1)-T(i))/dx))           - (invY*T(i)*invro(i)*((ro(i+1)-ro(i))/dx))
dTbardt(i) = -(v(i)*((T(i+1)-T(i))/dx))  - ((Y-1)*T(i)*((v(i+1)-v(i))/dx))     - ((Y-1)*T(i)*v(i)*((lnA(i+1)-lnA(i))/dx))

robar(i)    = ro(i)+drobardt(i)*dt
invrobar(i) = 1.0d0/robar(i)
vbar(i)     = v(i)+dvbardt(i)*dt
Tbar(i)     = T(i)+dTbardt(i)*dt

end do

!************************corrector step*****************************************
 do  i = 2,nx-1
robar(1) = ro(1)
vbar(1)  = v(1)
Tbar(1)  = T(1)


drodblbardt(i) =-(robar(i)*((vbar(i)-vbar(i-1))/dx))-(robar(i)*vbar(i)*((lnA(i)-lnA(i-1))/dx))-(vbar(i)*((robar(i)-robar(i-1))/dx))
dvdblbardt(i)  =-(vbar(i)*((vbar(i)-vbar(i-1))/dx)) -(invY*((Tbar(i)-Tbar(i-1))/dx))-(Tbar(i)*invrobar(i)*invY*((robar(i)-robar(i-1))/dx))
dTdblbardt(i)  =-(vbar(i)*((Tbar(i)-Tbar(i-1))/dx)) -((Y-1)*Tbar(i)*((vbar(i)-vbar(i-1))/dx))-((Y-1)*Tbar(i)*vbar(i)*(lnA(i)-lnA(i-1))/dx)
end do

!*********Average-of-Derivatives-Obtained-From-Predictor-&-Corrector-Steps******
do  i = 2,nx-1
drodtavg(i) = 0.50d0*(drobardt(i)+drodblbardt(i))
dvdtavg(i) =  0.50d0*(dvbardt(i) +dvdblbardt(i))
dTdtavg(i) =  0.50d0*(dTbardt(i) +dTdblbardt(i))
end do

!************************updating solutions*************************************
do i= 2,nx-1
ro(i)   = ro(i) + drodtavg(i)*dt
v(i)    = v(i)  + dvdtavg(i)*dt
invv(i) = 1.0d0/v(i)
T(i)    = T(i)  + dTdtavg(i)*dt
p(i)    = ro(i)*T(i)
e(i)    = T(i)
end do

!***********************calculating time step***********************************
do i=1,nx
velsound(i) = SQRT(T(i))
dt1(i) = (CFL*dx)/(velsound(i)+V(i))

 end do
dt=minval(dt1)

!******************logical way to calculate dt**********************************

!print*,'dt=',dt
!do i=1,101
!if((dt1(i)-dt1(1))<=0) dt=dt1(i)
!end do




!*************************outputfiles*******************************************

if (mod(nstep,100) == 0 .or. nstep == maxstep) write(*,120) nstep,time,ro(nx/2),V(nx/2),T(nx/2)

120 format(i8,5(1x,E15.4E3)) 
if(mod(nstep,1)==0) then 

open (unit=13,file='results/maccormack_n31.dat',status='replace')
write (13,03) 'title ="',time,nstep,'"'
WRITE (13,*)'VARIABLES = "x","Area","ro","V","T","P","e"'
write (13,104) 'ZONE i=',nx,',DATAPACKING=POINT'

     do i = 1,nx
  write(13,97) x(i),Area(i),ro(i),V(i),T(i),p(i),e(i)
     end do
end if
 close(13)
104 format((A,I3),A)
97  format(7(1X,F10.6))
03  format(A,F20.10,I9,A)

enddo     !time loop ends

end program nozzle_maccormack














