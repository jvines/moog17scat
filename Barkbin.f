
      program barkbin
c******************************************************************************
c     Write <file>.bin for Barklem.dat and BarklemUV.dat, parsed exactly as
c     Gammabark.f parses them, for Gammabark.f to read unformatted.
c******************************************************************************
      implicit real*8 (a-h,o-z)
      real*8 wavebk(30000), idbk(30000), gammabk(30000), alphabk(30000)
      real*8 gammarad(30000)
      character*80 line
      character*256 fname
      integer ifile, numbark

      do ifile=1,2
         if (ifile .eq. 1) then
            fname = 'Barklem.dat'
         else
            fname = 'BarklemUV.dat'
         endif
         open (35, file=fname, status='old')
         do k=1,30000
            call blankstring (line)
            read (35,1001,end=10) line
            read (line,*) wavebk(k), idbk(k), gammabk(k), alphabk(k)
            if (line(34:) .ne. '    ') then
               read(line(34:),*) gammarad(k)
            else
               gammarad(k) = 0.0
            endif
         enddo
10       numbark = k -1
         close (35)
         open (37, file=trim(fname)//'.bin', access='stream',
     .         form='unformatted', status='replace')
         write (37) numbark
         write (37) (wavebk(k),k=1,numbark), (idbk(k),k=1,numbark),
     .              (gammabk(k),k=1,numbark), (alphabk(k),k=1,numbark),
     .              (gammarad(k),k=1,numbark)
         close (37)
         write (*,*) trim(fname)//'.bin', numbark
      enddo
1001  format (a80)
      end
