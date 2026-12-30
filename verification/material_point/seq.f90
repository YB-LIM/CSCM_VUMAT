! Prescribed strain sequences through the VUMAT, one point per call. argv: params, input, output (raw real*8)
! input row : reset, repeat, dt, h, de11,de22,de33,de12,de23,de31 (tension positive); output row (after the last repeat): stress(6), state(24), Eint, Einel
program sq
 implicit double precision(a-h,o-z)
 double precision::pr(38),r(10),de(1,6),so(1,6),sn(1,6),st(1,32),sv(1,32),dta(3),z(1,9),cl(1),rho(1),a(1),b(1),c(1),d(1); integer::ji(6); character(80)::cm; character(200)::f,g,h
 call get_command_argument(1,f); call get_command_argument(2,g); call get_command_argument(3,h)
 open(10,file=f); read(10,*)pr; open(11,file=g,access='stream',form='unformatted',status='old'); open(12,file=h,access='stream',form='unformatted',status='replace')
 ji=0; cm='C'; z=0; rho=1; dta=0
 do
  read(11,end=9)r
  if(r(1)>.5d0)then; so=0; st=0; a=0; b=0; endif
  dta(1)=r(3); cl=r(4); de(1,:)=r(5:10)
  do i=1,nint(r(2))
   call vumat(1,3,3,32,0,38,ji,1.d0,1.d0,dta,cm,z,cl,pr,rho,de,z,z,z,z,z,so,st,a,b,z,z,z,z,sn,sv,c,d); so=sn; st=sv; a=c; b=d
  enddo
  write(12)sn,sv(1,1:24),c,d
 enddo
9 end program
