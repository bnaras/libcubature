# NOT PART OF cubature-1.0.2
# Written by Balasubramanian Narasimhan in December 2016 for the R package
# cubature. The original is in Makefile.orig.
#
#  Build the library.
#

libcubature.a: hcubature.o pcubature.o
	${AR} cr libcubature.a  hcubature.o pcubature.o
	${RANLIB} libcubature.a
#
# To clean things up.
#
clean:
	rm -f *.o
	rm -f libcubature.a cubature.ts





