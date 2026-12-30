! Stress-path control: strain 1 prescribed, sigma_2 = c2 sigma_1 + q2, sigma_3 = c3 sigma_1 + q3 (tension positive), Newton on the two lateral strains.
! argv: params, case file (name n rate h target c2 q2 c3 q3 p)  p = hydrostatic preload pressure
program pt
 implicit double precision(a-h,o-z)
 double precision::pr(38),de(1,6),so(1,6),sn(1,6),st(1,32),sv(1,32),dta(3),z(1,9),cl(1),rho(1),a(1),b(1),c(1),d(1),e(6); integer::ji(6); character(80)::cm; character(200)::f,g,nm
 call get_command_argument(1,f); call get_command_argument(2,g); open(10,file=f); read(10,*)pr; open(11,file=g)
 ji=0; cm='C'; z=0; rho=1; dta=0
 do
  read(11,*,end=9)nm,n,rate,cl(1),tg,c2,q2,c3,q3,p
  open(12,file='formal/'//trim(nm)//'.csv'); write(12,'(a)')'x'; so=0; st=0; a=0; b=0; e=0; de=0; dta(1)=1
  do i=1,20; de(1,1:3)=-p/(3*pr(2))/20; call one; call acc; enddo
  de1=(tg-e(1))/n; dta(1)=abs(de1)/rate; x=0; y=0; hh=1d-4*abs(de1)
  do i=1,n
   de=0; de(1,1)=de1
   do it=1,80
    de(1,2)=x; de(1,3)=y; call one; r1=sn(1,2)-c2*sn(1,1)-q2; r2=sn(1,3)-c3*sn(1,1)-q3
    if(max(abs(r1),abs(r2))<1d-8)exit
    de(1,2)=x+hh; call one; a11=(sn(1,2)-c2*sn(1,1)-q2-r1)/hh; a21=(sn(1,3)-c3*sn(1,1)-q3-r2)/hh
    de(1,2)=x; de(1,3)=y+hh; call one; a12=(sn(1,2)-c2*sn(1,1)-q2-r1)/hh; a22=(sn(1,3)-c3*sn(1,1)-q3-r2)/hh
    dt=a11*a22-a12*a21; if(abs(dt)<1d-3)then; a11=pr(2)+4*pr(1)/3; a22=a11; a12=0; a21=0; dt=a11*a22; endif
    dx=-(a22*r1-a12*r2)/dt; dy=-(a11*r2-a21*r1)/dt; w=min(1.d0,3*abs(de1)/max(abs(dx),abs(dy),1d-30)); if(it>40)w=w*.5d0; x=x+w*dx; y=y+w*dy
   enddo
   de(1,2)=x; de(1,3)=y; call one; res=max(abs(r1),abs(r2)); call acc; write(12,'(22(es17.9,","),es17.9)')e(1:3),sn(1,1:3),sv(1,1:3),sv(1,13),sv(1,17),sv(1,21),sv(1,22),sv(1,24),c,d,sv(1,14),sv(1,18),sv(1,15),sv(1,19),sv(1,16),sv(1,20),res
  enddo
  close(12)
 enddo
9 continue
contains
 subroutine one
  call vumat(1,3,3,32,0,38,ji,1.d0,1.d0,dta,cm,z,cl,pr,rho,de,z,z,z,z,z,so,st,a,b,z,z,z,z,sn,sv,c,d)
 end subroutine
 subroutine acc
  e=e+de(1,:); so=sn; st=sv; a=c; b=d
 end subroutine
end program
