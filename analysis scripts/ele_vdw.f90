       program ele_vdw_cal
       implicit none

           integer(kind=4)::i,j,k,l,natom,ist,ist1,&
                            n,nn,ntype,iacj,ic
           integer(kind=4),allocatable::iac(:),ico(:),resnum(:)
           real(kind=8),allocatable::charge(:),coord(:,:),&
                                     cn1(:),cn2(:)
           character(len=4),allocatable::atomname(:)
           real(kind=8)::dist,dist2,dinv6,dinv12,&
                         etotal,energy2body,ele,evdw,&
                         temp(3),vdw_6,vdw_12,evdw1,ele2,evdw2,&
                         dinv8,dinv14,ele1,ebond,emm,&
                         xer,yer,zer,xcent,ycent,zcent,cut,rqm,xij,yij,&
                        zij,xkj,ykj,zkj,rij,rkj,rik,ct0,ct1,ct2,cst,&
                        ant,df,dfw,st,sth,cik,cii,ckk,dt1,dt2,dt3,dt4,&
                        dt5,dt6,dt7,dt8,dt9
           character(len=80)::fline
           character(len=20)::filename

      open(5,file='./com.top')    !top file         
      do while(.true.)
       read(5,'(A80)',iostat=ist)fline                                                  
       if(ist/=0)exit                                                                   
        if(fline(1:14).eq.'%FLAG POINTERS')then                                         
         read(5,*)                                                                      
         read(5,'(2I8)')natom,ntype                                                    
         allocate(charge(natom))
         allocate(atomname(natom))
         allocate(resnum(natom))
         allocate(coord(natom,3))
         allocate(iac(natom))
         allocate(ico(ntype*ntype))
         allocate(cn1(-1:ntype*(ntype+1)/2))
         allocate(cn2(-1:ntype*(ntype+1)/2))
        endif
        if(fline(1:12).eq.'%FLAG CHARGE')then                                           
         read(5,*)                                                                      
         read(5,1001)(charge(i),i=1,natom)                                              
        endif
        if(fline(2:21).eq.'FLAG ATOM_TYPE_INDEX') then                                  
         read(5,*)
         read(5,1006)(iac(i),i=1,natom)
        endif
        if(fline(2:26).eq.'FLAG NONBONDED_PARM_INDEX') then                             
         read(5,*)
         read(5,1006)(ico(i),i=1,ntype*ntype)                                           
        endif
        if(fline(2:25).eq.'FLAG LENNARD_JONES_ACOEF') then                              
         read(5,*)
         read(5,1001)(cn1(i),i=1,ntype*(ntype+1)/2)                                     
        endif                                                                           
        if(fline(2:25).eq.'FLAG LENNARD_JONES_BCOEF') then                              
         read(5,*)                                                                      
         read(5,1001)(cn2(i),i=1,ntype*(ntype+1)/2)                                     
        endif                                                                           
      enddo
1001  format(5E16.8)                                                                    
1006  format(10I8)                                                                      
      close(5)
      
      open(5,file='./com.pdb')     !pdb file
      do while(.true.)
       read(5,'(A80)',iostat=ist)fline
       if(ist/=0)exit
       if(fline(1:4).eq.'ATOM')then
        read(fline,'(6x,I5)')i
        read(fline,'(12x,a4)')atomname(i)
        read(fline,'(22x,I4)')resnum(i)
       endif
      enddo
      close(5)

      n=0
      nn=0
     open(010,file='md.list')   !crd file 
      do while(.true.)
      read(010,'(a20)',iostat=ist1)filename
      if(ist1/=0)exit  
      open(001,file=trim(adjustl(filename)))
      open(126,file='ele_vdw.dat')
         do while(.true.)
         read(001,*)
         read(001,'(10f8.3)',iostat=ist)((coord(k,j),j=1,3),k=1,natom)
         if(ist/=0)exit
         ele=0.0
         evdw=0.0
         n=n+1
      if((n.ge.1).and.(mod(n,1)==0))then
       nn=nn+1
       do l=4877,4913            !atom of residue
       do k=1,4876          !atom of ligand
       dist2=(coord(k,1)-coord(l,1))**2+&
                (coord(k,2)-coord(l,2))**2+&
                (coord(k,3)-coord(l,3))**2
          dist=sqrt(dist2)
          ele=ele+charge(k)*charge(l)/dist
          iacj=ntype*(iac(l)-1)
          ic=ico(iacj+iac(k))
          dinv6=1.0/(dist2*dist2*dist2)
          dinv12=dinv6**2
          vdw_6=cn2(ic)*dinv6
          vdw_12=cn1(ic)*dinv12
          evdw=evdw+(vdw_12-vdw_6)
         enddo
         write(126,*)ele,evdw
         ele=0
         evdw=0 
        enddo
      endif  
         enddo
      close(001)
      enddo
     close(010)
     close(126)


      end program
