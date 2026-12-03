program driver
implicit none
integer, parameter :: nrestr=2, nrep=3
double precision :: rav(3,nrestr,nrep), fav(3,nrestr,nrep), tang(3,nrestr,nrep), devav(3,nrestr,nrep)
double precision :: ftrue(3,nrestr,nrep), ftang(3,nrestr,nrep), fperp(3,nrestr,nrep), fspring(3,nrestr,nrep), dontg(3,nrestr,nrep)
double precision :: profile(2,nrep), maxforceband, stepl, kspring
logical :: relaxd, equispaced
integer :: opt, j
rav=0.d0; fav=0.d0; devav=0.d0; dontg=0.d0; profile=0.d0; kspring=500.d0
! atom 1: corner (0,0,0)->(3,0,0)->(3,1,0); atom 2: straight, uneven (0,0,0)->(0,1,0)->(0,3,0)
rav(:,1,1)=(/0d0,0d0,0d0/); rav(:,1,2)=(/3d0,0d0,0d0/); rav(:,1,3)=(/3d0,1d0,0d0/)
rav(:,2,1)=(/0d0,0d0,0d0/); rav(:,2,2)=(/0d0,1d0,0d0/); rav(:,2,3)=(/0d0,3d0,0d0/)
fav(:,1,2)=(/1d0,2d0,0d0/); fav(:,2,2)=(/2d0,0d0,1d0/)
do opt=0,1
  call gettang(rav,tang,nrestr,nrep,opt,profile)
  write(*,'(a,i1,a,6f10.5)') "tangoption=",opt," tang(atom1,atom2) img2:", tang(:,1,2), tang(:,2,2)
end do
call gettang(rav,tang,nrestr,nrep,0,profile)
call getnebforce(rav,devav,fav,tang,nrestr,nrep,kspring,maxforceband,2.25d0,relaxd,ftrue,ftang,fperp,fspring,.true.,dontg,.false.)
write(*,'(a,6f10.5)') "fperp img2:", fperp(:,1,2), fperp(:,2,2)
write(*,'(a,6f10.4)') "fspring img2:", fspring(:,1,2), fspring(:,2,2)
write(*,'(a,f10.5)') "maxforceband (max per-atom |fperp|):", maxforceband
call steep(rav,fperp,nrep,2,0.01d0,maxforceband,nrestr,stepl,.true.)
write(*,'(a,f8.5,a,6f10.5)') "smartstep stepl=",stepl,"  new img2:", rav(:,1,2), rav(:,2,2)
rav(:,1,2)=(/3d0,0d0,0d0/); rav(:,2,2)=(/0d0,1d0,0d0/)
call getdistrightminusleft(rav, nrep, nrestr, equispaced, 0.001d0)
write(*,'(a,l2,a)') "equispaced (atom1 gaps 3 vs 1, atom2 gaps 1 vs 2):", equispaced, "  <- expected F"
rav(:,2,2)=(/0d0,1.5d0,0d0/)
call getdistrightminusleft(rav, nrep, nrestr, equispaced, 0.001d0)
write(*,'(a,l2,a)') "equispaced (atom1 still 3 vs 1, atom2 now 1.5 vs 1.5):", equispaced, "  <- only last atom checked if T"
end program driver
