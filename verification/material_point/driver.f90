! Material-point driver: calls the VUMAT the way Abaqus does and writes strain, stress and state.
! argv: params file, case file. Case line: name mode n rate L  target  p   (compression positive targets)
! mode 1 axial strain, lateral stress = p ; 2 fixed strain direction (6 numbers follow) ; 3 as 1 but path back to the 2nd target
program drv
 implicit double precision (a-h,o-z)
 integer,parameter::ns=32,nb=1
 double precision::pr(38),de(nb,6),sold(nb,6),snew(nb,6),st(nb,ns),sn(nb,ns),dta(2*nb+1),cl(nb),rho(nb),ei(nb),en(nb),eo(nb),ep(nb),z(nb,9),dir(6),eps(6),cr(1,3),tg(2)
 integer::ji(6); character(80)::cm; character(200)::f1,f2,nm
 call get_command_argument(1,f1); call get_command_argument(2,f2); open(10,file=f1); read(10,*)pr; close(10); open(11,file=f2)
 cm='CSCM'; rho=2.4d-9; z=0; cr=0; ji=0; ji(5)=1
 do
  read(11,*,end=9)nm,mode,n,rate,cl(1),tg(1),tg(2),p,dir
  open(12,file=trim(nm)//'.csv'); write(12,'(a)')'e11,e22,e33,e12,e23,e31,s11,s22,s33,s12,s23,s31,d,kappa,evp,flag,Gret,Kret,Eint,Einel,rsb,rsd,r0b,r0d'
  eps=0; sold=0; st=0; ei=0; eo=0; t=0; el=0; de=0; nseg=1; if(mode==3)nseg=2
  if(p>0)then  ! hydrostatic stage, elastic range, 20 steps
   do i=1,20; de(1,1:3)=-p/(3*pr(2))/20; call one(20.d0*0+1.d-4); call acc; enddo
  endif
  a0=eps(1); fr=0
  do is=1,nseg
   a1=-tg(is); if(is==1)then; a=a0; else; a=-tg(1); endif
   dea=(a1-a)/n; dt=abs(dea)/rate
   if(mode==2)then
    dt=abs(tg(1))/n/rate
    do i=1,n; de(1,:)=dir*tg(1)/n; call one(dt); call acc; enddo
   else
    x=0
    do i=1,n
     de=0; de(1,1)=dea; h=1.d-3*abs(dea)
     do it=1,60   ! lateral strain increment from the lateral stress condition
      de(1,2)=x; de(1,3)=x; call one(dt); r=snew(1,2)+p; if(abs(r)<1.d-9*max(1.d0,p))exit
      de(1,2)=x+h; de(1,3)=x+h; call one(dt); r2=snew(1,2)+p; dr=(r2-r)/h
      if(dr<1.d-4)dr=pr(2)+pr(1)/3; dx=-r/dr; dx=sign(min(abs(dx),3*abs(dea)),dx); x=x+dx
     enddo
     de(1,2)=x; de(1,3)=x; call one(dt); call acc
    enddo
   endif
  enddo
  close(12)
 enddo
9 continue
contains
 subroutine one(ddt)
  double precision::ddt
  dta=0; dta(1)=ddt
  call vumat(1,3,3,ns,0,38,ji,t+ddt,t+ddt,dta,cm,cr,cl,pr,rho,de,z,z,z,z,z,sold,st,ei,eo,z,z,z,z,snew,sn,en,ep)
 end subroutine
 subroutine acc
  eps=eps+de(1,:); sold=snew; st=sn; ei=en; eo=ep; t=t+dta(1)
  write(12,'(23(es16.8,","),es16.8)')eps,snew,st(1,22),st(1,13),st(1,24),st(1,23),dta(2),dta(3),ei*rho,eo*rho,st(1,14),st(1,18),st(1,15),st(1,19)
 end subroutine
end program
