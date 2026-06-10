!-----------------------------------------------------------------------
! Quasi-1D compressible nozzle flow - first-order upwind scheme
!
! This cleaned solver preserves the original educational first-order
! upwind formulation. Run without arguments for the smooth nozzle case;
! run with the argument 'shock' for the shock-containing back-pressure case.
!
! Author: Mohammad Shahid
!-----------------------------------------------------------------------
program nozzle_upwind
implicit none

integer                        :: i,nstep,it
integer, parameter             :: maxstep=2000000,gsmax=10000,nX=101
double precision               :: dx,invdx,dt=1e-3
double precision,dimension(nX) ::x,Vdrodx,VdVdx,VdTdx,rodVdx,roVdlnAdx,invgamadTdx,Tinvgamarodrodx,rhscontinuity,rhsmomentum,rhsenergy
double precision,dimension(nX) ::p,T,e,v,ro,Area,lnA,invro,invv,dt1,velsound,gamaminus1TdVdx,gamaminus1TVdlnAdx
double precision               :: time,tmp,sumav,sumnor,half,Vrgt,Vlft
double precision,parameter     :: errorstop=1E-6,CFL=0.15d0,Y=1.40d0,invY=1.0d0/Y
                   logical     :: SHOCK=.false.
character(len=32)             :: mode

half=1.0d0/2.0d0

call get_command_argument(1, mode)
if (trim(mode) == 'shock') SHOCK = .true.

!****************************mesh generation************************************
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

!****************************initial condition**********************************
time       = 0.0d0
!v(2:nx-1)  = 0.1d0
!ro(2:nx-1) = 0.1d0
!T(2:nx-1)  = 0.1d0
do i=2,nx-1
T(i)  = 1-(0.2314d0*x(i))
v(i)  = 0.10d0
ro(i) = 1-(0.3146d0*x(i))

end do
!time loop begins
nstep=0
do while( nstep < maxstep)
  nstep  = nstep + 1
  time   = time + dt 

!****************************boundary conditions********************************

!subsonic inlet
ro(1)    = 1.0d0
T(1)     = 1.0d0
v(1)     = 2.0d0*v(2)-v(3)
p(1)     = ro(1) * T(1)
e(1)     = T(1)
invro(1) =1.0d0/ro(1)
if (SHOCK) then
!subsonic exit
ro(nx)   = 2.0d0 * ro(nx-1) -ro(nx-2)
v(nx)    = 0.152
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

!*********************************First Order Upwind****************************

  do i=2,nX-1
		                 Vrgt     = (V(i+1) +   V(i))/2.0d0
		                 Vlft     = (V(i)   + V(i-1))/2.0d0
                     invro(i) = 1.0d0/ro(i)

!*********************************CONVECTING TERM*******************************

 			            if    (Vrgt > 0 .and. Vlft > 0) then
                   Vdrodx(i)  = (V(i)*((ro(i)-ro(i-1))/dx))
                   VdVdx (i)  = (V(i)*((V(i )- V(i-1))/dx))
                   VdTdx (i)  = (V(i)*((T(i )- T(i-1))/dx))
  

	                elseif(Vrgt < 0 .and. Vlft < 0) then

	                 Vdrodx(i)  = (V(i)*((ro(i+1)-ro(i))/dx)) 
                   VdVdx (i)  = (V(i)*(( V(i+1)- V(i))/dx)) 
                   VdTdx (i)  = (V(i)*(( T(i+1)- T(i))/dx)) 
    
		
		              endif
  enddo	
 
!*******************************NON CONVECTIVE TERM*****************************
do i=2,nX-1
  			         rodVdx(i)   =   ro(i)*(0.50d0*(V(i+1)-V(i-1))/dx)
				      roVdlnAdx(i)   =   ro(i)*V(i)*(0.50d0*(lnA(i+1)-lnA(i-1))/dx)
	
  			    invgamadTdx(i)   =   invY*(0.50d0*(T(i+1)-T(i-1))/dx)
  		  Tinvgamarodrodx(i)   =   invY*T(i)*invro(i)*(0.50d0*(ro(i+1)-ro(i-1))/dx)

			  gamaminus1TdVdx(i)   =   T(i)*(Y-1)*(0.50d0*(V(i+1)-V(i-1))/dx)
     gamaminus1TVdlnAdx(i)   =   T(i)* V(i)*(Y-1)*(0.50d0*(lnA(i+1)-lnA(i-1))/dx)
 enddo
!*******************************updating solutions******************************
	do i=2,nX-1


			rhscontinuity(i) = - rodVdx(i) -       roVdlnAdx(i) -             Vdrodx(i)
			  rhsmomentum(i) = -  VdVdx(i) -     invgamadTdx(i) -    Tinvgamarodrodx(i)
          rhsenergy(i) = -  VdTdx(i) - gamaminus1TdVdx(i) - gamaminus1TVdlnAdx(i)

								 ro(i) =  ro(i) + rhscontinuity(i)*dt
								  V(i) =   V(i) +   rhsmomentum(i)*dt
									T(i) =   T(i) +     rhsenergy(i)*dt
									P(i) =	 T(i)*ro(i)
									e(i) =   T(i)
		enddo

!--------------------------------check for NAN----------------------------------
			do i=2,nX-1
				if (T(i) < 0.0d0 .or. ro(i) < 0.0d0) then
					open (unit=19,file='blow.dat')
					write(19,147) nstep,i,T(i),ro(i)
      147 format(I10,1(1X,I4),2(1X,E15.6))    
	 				close(19)
					stop	
				endif
			end do

!*****************************calculating time step*****************************
do i=1,nx
velsound(i) = SQRT(T(i))
dt1(i) = (CFL*dx)/(velsound(i)+V(i))

 end do
dt=minval(dt1)

!print*,'dt=',dt
!do i=1,101
!if((dt1(i)-dt1(1))<=0) dt=dt1(i)
!end do


!*********************************outputfiles***********************************

if (mod(nstep,100000) == 0 .or. nstep == maxstep) write(*,120) nstep,time,ro(nx/2),V(nx/2),T(nx/2)

120 format(i8,5(1x,E15.4E3)) 
if(nstep == maxstep) then 

if (SHOCK) then
open (unit=13,file='results/upwind_shock_n101.dat',status='replace')
else
open (unit=13,file='results/upwind_n101.dat',status='replace')
endif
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

end program nozzle_upwind











