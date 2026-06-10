!-----------------------------------------------------------------------
! Quasi-1D compressible nozzle flow - QUICK-type scheme
!
! This cleaned solver preserves the original educational QUICK-type
! discretization for the smooth nozzle-flow comparison case. The maximum
! iteration count is reduced to a practical converged value for GitHub use.
!
! Author: Mohammad Shahid
!-----------------------------------------------------------------------
program nozzle_quick
implicit none

integer                        :: i,nstep,it
integer, parameter             :: maxstep=500000,gsmax=10000,nX=101
double precision               ::dx,invdx,dt=1e-4
double precision,dimension(nx) ::x,Vdrodx,VdVdx,VdTdx,rodVdx,roVdlnAdx
double precision,dimension(nx) ::invgamadTdx,Tinvgamarodrodx,rhscontinuity
double precision,dimension(nx) ::gamaminus1TdVdx,gamaminus1TVdlnAdx
double precision,dimension(nx) ::rhsmomentum,rhsenergy
double precision,dimension(nx) ::p,T,e,v,ro,Area,lnA,invro,invv,dt1,velsound
double precision               :: time,tmp,sumav,sumnor,half,w1,w2,w3,Vrgt,Vlft
double precision,parameter     :: errorstop=1E-6,CFL=0.17d0,Y=1.40d0,invY=1.0d0/Y
                       logical :: SHOCK=.false.
half=1.0d0/2.0d0

!************************Weights used in QUICK scheme***************************

w1=6.0d0/8.0d0
w2=3.0d0/8.0d0
w3=1.0d0/8.0d0

!******************************mesh generation**********************************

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

!*****************************initial condition*********************************
time        = 0.0d0
!v(2:nx-1)  = 0.1d0
!ro(2:nx-1) = 0.1d0
!T(2:nx-1)  = 0.1d0
do i=2,nx-1
ro(i) = 1-(0.3146d0*x(i))
T(i)  = 1-(0.2314d0*x(i))
v(i)  = (0.10d0+1.09*x(i))*sqrt(T(i))
end do
!******************************Time loop begins*********************************
nstep=0
do while( nstep < maxstep)
  nstep  = nstep + 1
  time   = time + dt 

!*****************************boundary conditions*******************************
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
ro(nx)   = 0.1
T(nx)    = 2.0d0 * T(nx-1) -T(nx-2)
p(nX)    = ro(nX)* T(nX)
ro(nx)=p(nx)/T(nx)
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
 
!*********values at points 2 and nx-1 calculated separately*********************

				    Vdrodx(2) =    V(2)* (0.50d0*(( ro(3) -  ro(1))/dx))
				     VdVdx(2) =    V(2)* (0.50d0*((  v(3) -   v(1))/dx))
					   VdTdx(2) =    V(2)* (0.50d0*((  T(3) -   T(1))/dx))

				 Vdrodx(nx-1) = V(nx-1)* (0.50d0*(( ro(nx) -  ro(nx-2))/dx))
				  VdVdx(nx-1) = V(nx-1)* (0.50d0*((  v(nx) -   v(nx-2))/dx))
					VdTdx(nx-1) = V(nx-1)* (0.50d0*((  T(nx) -   T(nx-2))/dx))

!*********************************QUICK SCHEME**********************************
  do i=3,nX-2
		           Vrgt = ( V(i+1) + V(i)  )/2.0d0
		           Vlft = ( V(i)   + V(i-1))/2.0d0
      
	
		 if (Vrgt > 0 .and. Vlft > 0) then

   Vdrodx(i) = (V(i)*(w1*ro(i) + w2*ro(i+1) - w3*ro(i-1))/dx)-(V(i)*(w1*ro(i-1) + w2*ro(i) - w3*ro(i-2))/dx)   
		VdVdx(i) = (V(i)*(w1* V(i) + w2* V(i+1) - w3* V(i-1))/dx)-(V(i)*(w1* V(i-1) + w2* V(i) - w3* V(i-2))/dx)     
		VdTdx(i) = (V(i)*(w1* T(i) + w2* T(i+1) - w3* T(i-1))/dx)-(V(i)*(w1* T(i-1) + w2* T(i) - w3* T(i-2))/dx)     
										
!"caution" taking dx common can cause error
 
		 elseif (Vrgt < 0 .and. Vlft < 0) then  

   Vdrodx(i) = (V(i)*(w1*ro(i+1)+ w2* ro(i) - w3*ro(i+2))/dx)-(V(i)*(w1*ro(i)  + w2*ro(i-1) -w3*ro(i+1))/dx)       
		VdVdx(i) = (V(i)*(w1* V(i+1)+ w2*  V(i) - w3* V(i+2))/dx)-(V(i)*(w1* V(i)  + w2* V(i-1) -w3* V(i+1))/dx)      
		VdTdx(i) = (V(i)*(w1* T(i+1)+ w2*  T(i) - w3* T(i+2))/dx)-(V(i)*(w1* T(i)  + w2* T(i-1) -w3* T(i+1))/dx)	       
											
			endif
		enddo				
!*****************************NON CONVECTIVE TERM*******************************
do i=2,nx-1
                  invro(i)   =   1.0d0/ro(i)
  			         rodVdx(i)   =   ro(i)*(0.50d0*((V(i+1)-V(i-1))/dx))
				      roVdlnAdx(i)   =   ro(i)*V(i)*(0.50d0*((lnA(i+1)-lnA(i-1))/dx))
	
  			    invgamadTdx(i)   =   inVY*(0.50d0*((T(i+1)-T(i-1))/dx))
  		  Tinvgamarodrodx(i)   =   T(i)*invro(i)*invY*(0.50d0*((ro(i+1)-ro(i-1))/dx))

			  gamaminus1TdVdx(i)   =   T(i)*(Y-1)*(0.50d0*((V(i+1)-V(i-1))/dx))
     gamaminus1TVdlnAdx(i)   =   T(i)* V(i)*(Y-1)*(0.50d0*((lnA(i+1)-lnA(i-1))/dx))
end do
!************************************SOLUTIONS**********************************

	do i=2,nX-1
			rhscontinuity(i) = - rodVdx(i) -       roVdlnAdx(i) -             Vdrodx(i)
			  rhsmomentum(i) = -  VdVdx(i) -     invgamadTdx(i) -    Tinvgamarodrodx(i)
          rhsenergy(i) = -  VdTdx(i) - gamaminus1TdVdx(i) - gamaminus1TVdlnAdx(i)

								 ro(i) =  ro(i) + rhscontinuity(i)*dt
								  V(i) =   V(i) +   rhsmomentum(i)*dt
									T(i) =   T(i) +     rhsenergy(i)*dt
									P(i) =	 T(i)*ro(i)
									E(i) =   T(i)
		enddo

!------------------------------------check for NAN------------------------------
			do i=2,nX-1
				if (T(i) < 0.0d0 .or. ro(i) < 0.0d0) then
					open (unit=19,file='blow.dat')
					write(19,147) nstep,i,T(i),ro(i)
      147 format(I10,1(1X,I4),2(1X,E15.6))    
	 				close(19)
					stop	
				endif
			enddo
!**********************************calculating time step************************

do i=1,nx
velsound(i) = SQRT(T(i))
dt1(i) = (CFL*dx)/(velsound(i)+V(i))

 end do
dt=minval(dt1)

!logical way to calculate dt

!print*,'dt=',dt
!do i=1,101
!if((dt1(i)-dt1(1))<=0) dt=dt1(i)
!end do

!***********************************outputfiles*********************************

if (mod(nstep,100000) == 0 .or. nstep == maxstep) write(*,120) nstep,time,ro(nx/2),V(nx/2),T(nx/2)

120 format(i8,5(1x,E15.4E3)) 
if(nstep == maxstep) then 

open (unit=13,file='results/quick_n101.dat',status='replace')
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

end program nozzle_quick









