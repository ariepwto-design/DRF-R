c     Copyright (C) 2001-7  Leo Breiman and Adele Cutler and Merck & Co, Inc.
c     This program is free software; you can redistribute it and/or
c     modify it under the terms of the GNU General Public License
c     as published by the Free Software Foundation; either version 2
c     of the License, or (at your option) any later version.

c     This program is distributed in the hope that it will be useful,
c     but WITHOUT ANY WARRANTY; without even the implied warranty of
c     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
c     GNU General Public License for more details.
c
c     Modified by Andy Liaw and Matt Wiener:
c     The main program is re-written as a C function to be called from R.
c     All calls to the uniform RNG is replaced with R's RNG.  Some subroutines
c     not called are excluded.  Variables and arrays declared as double as
c     needed.  Unused variables are deleted.
c
c     SUBROUTINE BUILDTREE

      subroutine buildtree(a, b, cl, cat, maxcat, mdim, nsample,
     1     nclass, treemap, bestvar, bestsplit, bestsplitnext, tgini,
     1     nodestatus,nodepop, nodestart, classpop, tclasspop,
     1     x,ta,nrnodes, idmove, ndsize, ncase, mtry, iv,
     1     nodeclass, ndbigtree, win, wr, wl, mred, nuse, mind)

c     Buildtree consists of repeated calls to two subroutines, Findbestsplit
c     and Movedata.  Findbestsplit does just that--it finds the best split of
c     the current node.  Movedata moves the data in the split node right and
c     left so that the data corresponding to each child node is contiguous.
c     The buildtree bookkeeping is different from that in Friedman's original
c     CART program.  ncur is the total number of nodes to date.
c     nodestatus(k)=1 if the kth node has been split.  nodestatus(k)=2 if the
c     node exists but has not yet been split, and =-1 of the node is terminal.
c     A node is terminal if its size is below a threshold value, or if it is
c     all one class, or if all the x-values are equal.  If the current node k
c     is split, then its children are numbered ncur+1 (left), and
c     ncur+2(right), ncur increases to ncur+2 and the next node to be split is
c     numbered k+1.  When no more nodes can be split, buildtree returns to the
c     main program.

      implicit double precision(a-h,o-z)
      double precision x(mdim,nsample)
      integer a(mdim, nsample), cl(nsample), cat(mdim),
     1     treemap(2,nrnodes), bestvar(nrnodes),
     1     bestsplit(nrnodes), nodestatus(nrnodes), ta(nsample),
     1     nodepop(nrnodes), nodestart(nrnodes),
     1     bestsplitnext(nrnodes), idmove(nsample),
     1     ncase(nsample), b(mdim,nsample),
     1     iv(mred), nodeclass(nrnodes), mind(mred)

      double precision tclasspop(nclass), classpop(nclass, nrnodes),
     1     tclasscat(nclass, 53), win(nsample), wr(nclass),
     1     wl(nclass), tgini(mdim), xrand
      integer msplit, ntie
      integer bests, bestsn

      msplit = 0
      call zerv(nodestatus,nrnodes)
      call zerv(nodestart,nrnodes)
      call zerv(nodepop,nrnodes)
      call zermr(classpop,nclass,nrnodes)

      do j=1,nclass
         classpop(j, 1) = tclasspop(j)
      end do
      ncur = 1
      nodestart(1) = 1
      nodepop(1) = nuse
      nodestatus(1) = 2
c     start main loop
      do 30 kbuild = 1, nrnodes
c         call intpr("kbuild", 6, kbuild, 1)
c         call intpr("ncur", 4, ncur, 1)
         if (kbuild .gt. ncur) goto 50
         if (nodestatus(kbuild) .ne. 2) goto 30
c     initialize for next call to findbestsplit
         ndstart = nodestart(kbuild)
         ndend = ndstart + nodepop(kbuild) - 1
         do j = 1, nclass
            tclasspop(j) = classpop(j,kbuild)
         end do
         jstat = 0

         call findbestsplit(a,b,cl,mdim,nsample,nclass,cat,maxcat,
     1        ndstart, ndend,tclasspop,tclasscat,msplit, decsplit,
     1        bests,bestsn,ncase,jstat,mtry,win,wr,wl,mred,mind)
c         call intpr("jstat", 5, jstat, 1)
c         call intpr("msplit", 6, msplit, 1)
c     If the node is terminal, move on.  Otherwise, split.
         if (jstat .eq. -1) then
            nodestatus(kbuild) = -1
            goto 30
         else
            bestvar(kbuild) = msplit
            iv(msplit) = 1
            if (decsplit .lt. 0.0) decsplit = 0.0
            tgini(msplit) = tgini(msplit) + decsplit
            if (cat(msplit) .eq. 1) then
               bestsplit(kbuild) = dble(a(msplit,int(bests)))
               bestsplitnext(kbuild) = dble(a(msplit,int(bestsn)))
            else
               bestsplit(kbuild) = bests
               bestsplitnext(kbuild) = 0.0
            endif
         endif

         call movedata(x,a,ta,mdim,nsample,ndstart,ndend,idmove,ncase,
     1        msplit,cat,bests,bestsn,ndendl)
c         call intpr("ndend", 5, ndend, 1)
c         call intpr("ndendl", 6, ndendl, 1)
c     leftnode no.= ncur+1, rightnode no. = ncur+2.
         nodepop(ncur+1) = ndendl - ndstart + 1
         nodepop(ncur+2) = ndend - ndendl
         nodestart(ncur+1) = ndstart
         nodestart(ncur+2) = ndendl + 1

c     find class populations in both nodes
         do n = ndstart, ndendl
            nc = ncase(n)
            j=cl(nc)
            classpop(j,ncur+1) = classpop(j,ncur+1) + win(nc)
         end do
         do n = ndendl+1, ndend
            nc = ncase(n)
            j = cl(nc)
            classpop(j,ncur+2) = classpop(j,ncur+2) + win(nc)
         end do
c         call intpr("nL", 2, nodepop(ncur+1), 1)
c         call intpr("nR", 2, nodepop(ncur+2), 1)
c     check on nodestatus
         nodestatus(ncur+1) = 2
         nodestatus(ncur+2) = 2
         if (nodepop(ncur+1).le.ndsize) nodestatus(ncur+1) = -1
         if (nodepop(ncur+2).le.ndsize) nodestatus(ncur+2) = -1
         popt1 = 0
         popt2 = 0
         do j = 1, nclass
            popt1 = popt1 + classpop(j,ncur+1)
            popt2 = popt2 + classpop(j,ncur+2)
         end do

         do j=1,nclass
            if (classpop(j,ncur+1).eq.popt1) nodestatus(ncur+1) = -1
            if (classpop(j,ncur+2).eq.popt2) nodestatus(ncur+2) = -1
         end do

         treemap(1,kbuild) = ncur + 1
         treemap(2,kbuild) = ncur + 2
         nodestatus(kbuild) = 1
         ncur = ncur+2
         if (ncur.ge.nrnodes) goto 50
 30   continue
 50   continue

      ndbigtree = nrnodes
      do k=nrnodes, 1, -1
         if (nodestatus(k) .eq. 0) ndbigtree = ndbigtree - 1
         if (nodestatus(k) .eq. 2) nodestatus(k) = -1
      end do

c     form prediction in terminal nodes
      do kn = 1, ndbigtree
      
         if (nodestatus(kn) .eq. -1) then
            pp = 0
            ntie = 1
            do j = 1, nclass
               if (classpop(j,kn) .gt. pp) then
                  nodeclass(kn) = j
                  pp = classpop(j,kn)
                  ntie = 1
               end if
c     Break ties at random:
               if (classpop(j,kn) .eq. pp) then
                  call rrand(xrand)
                  if (xrand .lt. 1.0 / ntie) then
                     nodeclass(kn)=j
                     pp=classpop(j,kn)
                  end if
                  ntie = ntie + 1
               end if		               
            end do
         end if
c         call intpr("node", 4, kn, 1)
c         call intpr("status", 6, nodestatus(kn), 1)
c         call intpr("pred", 4, nodeclass(kn), 1)
c         call dblepr("pop1", 4, classpop(1, kn), 1)
c         call dblepr("pop2", 4, classpop(2, kn), 1)
      end do
      return
      end

c     SUBROUTINE FINDBESTSPLIT
c     For the best split, msplit is the variable split on. decsplit is the
c     dec. in impurity.  If msplit is numerical, nsplit is the case number
c     of value of msplit split on, and nsplitnext is the case number of the
c     next larger value of msplit.  If msplit is categorical, then nsplit is
c     the coding into an integer of the categories going left.
      subroutine findbestsplit(a, b, cl, mdim, nsample, nclass, cat,
     1     maxcat, ndstart, ndend, tclasspop, tclasscat, msplit,
     2     decsplit, bests, bestsn, ncase, jstat, mtry, win, wr, wl,
     3     mred, mind)
      implicit double precision(a-h,o-z)
      integer a(mdim,nsample), cl(nsample), cat(mdim),
     1     ncase(nsample), b(mdim,nsample), nn, j
      double precision tclasspop(nclass), tclasscat(nclass,53), dn(53),
     1     win(nsample), wr(nclass), wl(nclass), xrand
      integer mind(mred), ncmax, ncsplit,nhit, ntie

      integer am(mdim,nsample),ncasem(nsample),jinm(nsample),msmm(mdim)
      integer m(ndend-ndstart+1),nusem,kk,y,p,t,nt
      double precision winm(nsample),tclasspopm(nclass),tclspm(nclass)
      integer bests,bestsn
      double precision tclasscatm(nclass,53),tclscm(nclass,53)

      if((ndend-ndstart+1) .ge. (nsample*0.1)) then
c----------------------------------------------------------------------
c--------------------Insert bootstrap sampling-------------------------
c----------------------------------------------------------------------
         call zervr(winm,nsample)
         call zervr(tclasspopm,nclass)
         call zerv(m,ndend-ndstart+1)
         call zerv(msmm,mred)
         call zerm(am,mdim,nsample)
         call zerv(ncasem,nsample)
         call zerv(jinm,nsample)

         do n = 1,nsample
            ncasem(n) = ncase(n)
         enddo
         do n = 1,mred
            msmm(n) = n
         enddo
         if(maxcat .eq. 1) then
            m = a(1, ndstart:ndend)
         else
            m = ncase(ndstart:ndend)
         endif

         do n = ndstart,ndend
10          continue
            call rrand(xrand)
            kk = int(xrand*nsample)
            if(kk.lt.nsample) kk=kk+1
            y = 0
            do j = 1, ndend-ndstart+1
               if(kk .eq. m(j)) y=1
            enddo
            if(y .ne. 1) goto 10
            winm(kk)=winm(kk)+1
            jinm(kk)=jinm(kk)+1
            tclasspopm(cl(kk))=tclasspopm(cl(kk))+1
         enddo

c----------------------------------------------------------------------
c------------------------Insert "modA" process-------------------------
c----------------------------------------------------------------------
         nusem=0
         do n=1,nsample
            do j=1,mred
               p=msmm(j)
               am(p,n)=a(p,n)
            enddo
            if(jinm(n).ge.1) nusem=nusem+1
         enddo
         do jj=1,mred
            p=msmm(jj)
            t=1
            nt=1
            if(cat(p).eq.1) then
               do n=1,nsample
               if(t.gt.nsample) goto 37
                  if(jinm(am(p,t)).ge.1) then
                     am(p,nt)=am(p,t)
                     t=t+1
                  else
                     do j=1,nsample-t
                        if(jinm(am(p,t+j)).ge.1) then
                           am(p,nt)=am(p,t+j)
                           t=t+j+1
                           goto 28
                        endif
                     enddo
                  endif
28                continue
                  nt=nt+1
                  if(nt.gt.nusem) goto 37
               enddo
37             continue
            endif
         enddo
         if(maxcat.gt.1) then
            t=1
            nt=1
            do n=1,nsample
               if(jinm(t).ge.1) then
                  ncasem(nt)=t
                  t=t+1
               else
                  do jj=1,nsample-t
                     if(jinm(t+jj).ge.1) then
                        ncasem(nt)=t+jj
                        t=t+jj+1
                        goto 58
                     endif
                  enddo
               endif
58             continue
               nt=nt+1
               if(nt.gt.nusem) goto 85
            enddo
85          continue
         endif

c----------------------------------------------------------------------
c-----------------------Start findbestsplit----------------------------
c----------------------------------------------------------------------
         ncmax = 10
         ncsplit = 512
c        compute initial values of numerator and denominator of Gini
         pno = 0.0
         pdo = 0.0
         do j = 1, nclass
            pno = pno + tclasspopm(j) * tclasspopm(j)
            pdo = pdo + tclasspopm(j)
         end do
         crit0 = pno / pdo
         jstat = 0

c        start main loop through variables to find best split
         critmax = -1.0e25
         do k = 1, mred
            mind(k) = k
         end do
         nn = mred
c        sampling mtry variables w/o replacement.
         do mt = 1, mtry
            call rrand(xrand)
            j = int(nn * xrand) + 1
            mvar = mind(j)
            mind(j) = mind(nn)
            mind(nn) = mvar
            nn = nn - 1
            lcat = cat(mvar)
            if (lcat .eq. 1) then
c        Split on a numerical predictor.
               rrn = pno
               rrd = pdo
               rln = 0
               rld = 0
               call zervr(wl, nclass)
               do j = 1, nclass
                  wr(j) = tclasspopm(j)
               end do
               ntie = 1
               do nsp = 1, nusem-1
                  nc = am(mvar, nsp)
                  u = winm(nc)
                  k = cl(nc)
                  rln = rln + u * (2 * wl(k) + u)
                  rrn = rrn + u * (-2 * wr(k) + u)
                  rld = rld + u
                  rrd = rrd - u
                  wl(k) = wl(k) + u
                  wr(k) = wr(k) - u
                  if (b(mvar, nc) .lt. b(mvar, am(mvar, nsp + 1))) then
c        If neither nodes is empty, check the split.
                     if (dmin1(rrd, rld) .gt. 1.0e-5) then
                        crit = (rln / rld) + (rrn / rrd)
                        if (crit .gt. critmax) then
                           best = dble(nsp)
                           critmax = crit
                           msplit = mvar
                           ntie = 1
                        end if
c        Break ties at random:
                        if (crit .eq. critmax) then
                           call rrand(xrand)
                           if (xrand .lt. 1.0 / ntie) then
                              best = dble(nsp)
                              critmax = crit
                              msplit = mvar
                           end if
                           ntie = ntie + 1
                        end if
                     end if
                  end if
               end do
            else
c        Split on a categorical predictor.  Compute the decrease in impurity.
               call zermr(tclasscatm, nclass, 53)
               do nsp = 1, nusem
                  nc = ncasem(nsp)
                  l = am(mvar, ncasem(nsp))
                  tclasscatm(cl(nc),l)=tclasscatm(cl(nc),l)+winm(nc)
               end do
               nnz = 0
               do i = 1, lcat
                  su = 0
                  do j = 1, nclass
                     su = su + tclasscatm(j, i)
                  end do
                  dn(i) = su
                  if(su .gt. 0) nnz = nnz + 1
               end do
               nhit = 0

               call zervr(tclspm,nclass)
               call zermr(tclscm, nclass, 53)
               do n = 1,nclass
                  tclspm(n) = tclasspopm(n)
               enddo
               do n = 1,nclass
                  do j = 1,53
                     tclscm(n,j) = tclasscatm(n,j)
                  enddo
               enddo

               if (nnz .gt. 1) then
                  if (nclass .eq. 2 .and. lcat .gt. ncmax) then
                     call catmaxb(pdo, tclscm, tclspm, nclass,
     &                    lcat, best, critmax, nhit, dn)
                  else
                     call catmax(pdo, tclscm, tclspm, nclass, lcat,
     &                    best, critmax, nhit, maxcat, ncmax, ncsplit)
                  end if
                  if (nhit .eq. 1) msplit = mvar
c               else
c                  critmax = -1.0e25
               end if
            end if
         end do
         if (critmax .lt. -1.0e10 .or. msplit .eq. 0) jstat = -1
         decsplit = critmax - crit0

         if(cat(msplit) .eq. 1) then
           do n = 1,nsample
              if(am(msplit, int(best)) .eq. a(msplit,n)) bests = n
              if(am(msplit, int(best)+1) .eq. a(msplit,n)) bestsn = n
           enddo
         endif

         if(cat(msplit) .gt. 1) bests = best

      endif

      if((ndend-ndstart+1) .lt. (nsample*0.1)) then

         ncmax = 10
         ncsplit = 512
c        compute initial values of numerator and denominator of Gini
         pno = 0.0
         pdo = 0.0
         do j = 1, nclass
            pno = pno + tclasspop(j) * tclasspop(j)
            pdo = pdo + tclasspop(j)
         end do
         crit0 = pno / pdo
         jstat = 0

c        start main loop through variables to find best split
         critmax = -1.0e25
         do k = 1, mred
            mind(k) = k
         end do
         nn = mred
c        sampling mtry variables w/o replacement.
         do mt = 1, mtry
            call rrand(xrand)
            j = int(nn * xrand) + 1
            mvar = mind(j)
            mind(j) = mind(nn)
            mind(nn) = mvar
            nn = nn - 1
            lcat = cat(mvar)
            if (lcat .eq. 1) then
c        Split on a numerical predictor.
               rrn = pno
               rrd = pdo
               rln = 0
               rld = 0
               call zervr(wl, nclass)
               do j = 1, nclass
                  wr(j) = tclasspop(j)
               end do
               ntie = 1
               do nsp = ndstart, ndend-1
                  nc = a(mvar, nsp)
                  u = win(nc)
                  k = cl(nc)
                  rln = rln + u * (2 * wl(k) + u)
                  rrn = rrn + u * (-2 * wr(k) + u)
                  rld = rld + u
                  rrd = rrd - u
                  wl(k) = wl(k) + u
                  wr(k) = wr(k) - u
                  if (b(mvar, nc) .lt. b(mvar, a(mvar, nsp + 1))) then
c        If neither nodes is empty, check the split.
                     if (dmin1(rrd, rld) .gt. 1.0e-5) then
                        crit = (rln / rld) + (rrn / rrd)
                        if (crit .gt. critmax) then
                           best = dble(nsp)
                           critmax = crit
                           msplit = mvar
                           ntie = 1
                        end if
c        Break ties at random:
                        if (crit .eq. critmax) then
                           call rrand(xrand)
                           if (xrand .lt. 1.0 / ntie) then
                              best = dble(nsp)
                              critmax = crit
                              msplit = mvar
                           end if
                           ntie = ntie + 1
                        end if
                     end if
                  end if
               end do
            else
c        Split on a categorical predictor.  Compute the decrease in impurity.
               call zermr(tclasscat, nclass, 53)
               do nsp = ndstart, ndend
                  nc = ncase(nsp)
                  l = a(mvar, ncase(nsp))
                  tclasscat(cl(nc),l) = tclasscat(cl(nc),l)+win(nc)
               end do
               nnz = 0
               do i = 1, lcat
                  su = 0
                  do j = 1, nclass
                     su = su + tclasscat(j, i)
                  end do
                  dn(i) = su
                  if(su .gt. 0) nnz = nnz + 1
               end do
               nhit = 0
               if (nnz .gt. 1) then
                  if (nclass .eq. 2 .and. lcat .gt. ncmax) then
                     call catmaxb(pdo, tclasscat, tclasspop, nclass,
     &                    lcat, best, critmax, nhit, dn)
                  else
                     call catmax(pdo, tclasscat, tclasspop,nclass,lcat,
     &                    best, critmax, nhit, maxcat, ncmax, ncsplit)
                  end if
                  if (nhit .eq. 1) msplit = mvar
c               else
c                  critmax = -1.0e25
               end if
            end if
         end do
         if (critmax .lt. -1.0e10 .or. msplit .eq. 0) jstat = -1
         decsplit = critmax - crit0

         if(cat(msplit) .eq. 1) then
            bests = best
            bestsn = best+1
         endif

         if(cat(msplit) .gt. 1) bests = best

      endif

      return
      end

C     ==============================================================
c     SUBROUTINE MOVEDATA
c     This subroutine is the heart of the buildtree construction. Based on the
c     best split the data in the part of the a matrix corresponding to the
c     current node is moved to the left if it belongs to the left child and
c     right if it belongs to the right child.

      subroutine movedata(x,a,ta,mdim,nsample,ndstart,ndend,idmove,
     1     ncase,msplit,cat,bests,bestsn,ndendl)
      implicit double precision(a-h,o-z)
      double precision x(mdim,nsample)
      integer a(mdim,nsample),ta(nsample),idmove(nsample),
     1     ncase(nsample),cat(mdim),icat(53), bests,bestsn
      integer idxb,idxbn,np
      double precision rt

c     compute idmove=indicator of case nos. going left

      if (cat(msplit) .eq. 1) then
         idxb = dble(a(msplit,int(bests)))
         idxbn = dble(a(msplit,int(bestsn)))
      endif
      rt = (x(msplit,idxb)+x(msplit,idxbn))/((1.0)*2)
      np = 0


      if (cat(msplit).eq.1) then
         do nsp=ndstart,int(bests)
            nc=a(msplit,nsp)
            idmove(nc)=1
         end do
         do nsp=int(bests)+1,int(bestsn)-1
            nc=a(msplit,nsp)
            if(x(msplit,nc).le.rt) then
               idmove(nc) = 1
               np = np + 1
            else
               idmove(nc) = 0
            endif
         end do
         do nsp=int(bestsn), ndend
            nc=a(msplit,nsp)
            idmove(nc)=0
         end do
c         ndendl = sum(idmove)
          ndendl = int(bests) + np
      else
         ndendl=ndstart-1
         l=cat(msplit)
         call unpackm(l,bests,icat)
         do nsp=ndstart,ndend
            nc=ncase(nsp)
            if (icat(a(msplit,nc)).eq.1) then
               idmove(nc)=1
               ndendl=ndendl + 1
            else
               idmove(nc)=0
            endif
         end do
      endif

c     shift case. nos. right and left for numerical variables.

      do 40 msh=1,mdim
         if (cat(msh).eq.1) then
            k=ndstart-1
            do 50 n=ndstart,ndend
               ih=a(msh,n)
               if (idmove(ih).eq.1) then
                  k=k+1
                  ta(k)=a(msh,n)
               endif
 50         continue
            do 60 n=ndstart,ndend
               ih=a(msh,n)
               if (idmove(ih).eq.0) then
                  k=k+1
                  ta(k)=a(msh,n)
               endif
 60         continue

            do 70 k=ndstart,ndend
               a(msh,k)=ta(k)
 70         continue
         endif

 40   continue
      ndo=0
      if (ndo.eq.1) then
         do 140 msh = 1, mdim
            if (cat(msh) .gt. 1) then
               k = ndstart - 1
               do 150 n = ndstart, ndend
                  ih = ncase(n)
                  if (idmove(ih) .eq. 1) then
                     k = k + 1
                     ta(k) = a(msh, ih)
                  endif
 150           continue
               do 160 n = ndstart, ndend
                  ih = ncase(n)
                  if (idmove(ih) .eq. 0) then
                     k = k + 1
                     ta(k) = a(msh,ih)
                  endif
 160           continue

               do 170 k = ndstart, ndend
                  a(msh,k) = ta(k)
 170           continue
            endif

 140     continue
      end if

c     compute case nos. for right and left nodes.

      if (cat(msplit).eq.1) then
         do 80 n=ndstart,ndend
            ncase(n)=a(msplit,n)
 80      continue
      else
         k=ndstart-1
         do 90 n=ndstart, ndend
            if (idmove(ncase(n)).eq.1) then
               k=k+1
               ta(k)=ncase(n)
            endif
 90      continue
         do 100 n=ndstart,ndend
            if (idmove(ncase(n)).eq.0) then
               k=k+1
               ta(k)=ncase(n)
            endif
 100     continue
         do 110 k=ndstart,ndend
            ncase(k)=ta(k)
 110     continue
      endif
      return
      end

c      subroutine myunpack(l,npack,icat)
c
c     npack is a long integer.  The sub. returns icat, an integer of zeroes and
c     ones corresponding to the coefficients in the binary expansion of npack.
c
c      integer icat(53),npack
c      do j=1,32
c         icat(j)=0
c      end do
c      n=npack
c      icat(1)=mod(n,2)
c      do k=2,l
c         n=(n-icat(k-1))/2
c         icat(k)=mod(n,2)
c      end do
c      end

c	-------------------------------------------------------
	  subroutine unpackm(l,npack,icat)
	  integer icat(53),npack,l,j,n,k
	  do j=1,53
		  icat(j)=0
	  enddo
	  n=npack
	  icat(1)=mod(n,2)
	  do k=2,l
		  n=(n-icat(k-1))/2
		  icat(k)=mod(n,2)
	  enddo
	  end

      subroutine zerv(ix,m1)
      integer ix(m1)
      do n=1,m1
         ix(n)=0
      end do
      end

      subroutine zervr(rx,m1)
      double precision rx(m1)
      do n=1,m1
         rx(n)=0.0d0
      end do
      end

      subroutine zerm(mx,m1,m2)
      integer mx(m1,m2)
      do i=1,m1
         do j=1,m2
            mx(i,j)=0
         end do
      end do
      end

      subroutine zermr(rx,m1,m2)
      double precision rx(m1,m2)
      do i=1,m1
         do j=1,m2
            rx(i,j)=0.0d0
         end do
      end do
      end

      subroutine zermd(rx,m1,m2)
      double precision rx(m1,m2)
      do i=1,m1
         do j=1,m2
            rx(i,j)=0.0d0
         end do
      end do
      end
