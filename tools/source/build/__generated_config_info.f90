write(output_unit,'(A)') 'build_info = {'
write(output_unit,'(A)') '  "version": "4.4.4-276-g8e8273b-dirty",'
write(output_unit,'(A)') '  "branch": "restart",'
write(output_unit,'(A)') '  "dimensions": "2",'
write(output_unit,'(A)') '  "precision": "DOUBLE",'
write(output_unit,'(A)') '  "build_type": "production",'
write(output_unit,'(A)') '  "system": "macosx.gnu",'
write(output_unit,'(A)') '  "build_tool": "make",'
write(output_unit,'(A)') '  "build_flags": {'
write(output_unit,'(A)') '    "FPP"  :"gcc -C -E -x assembler-with-cpp -D__&
   &HAS_MPI_IN_PLACE__ -D_OPENMP -DHDF5",'
write(output_unit,'(A)') '    "FPPF" :"-DP_X_DIM=2 -DOS_REV=\"4.4.4-276-g8e&
   &8273b-dirty\" -DFORTRANSINGLEUNDERSCORE -DPRECISION_DOUBLE -DENABLE_RAD&
   & -DENABLE_TILES -DENABLE_PGC -DENABLE_QED -DENABLE_SHEAR -DENABLE_CYLMO&
   &DES -DENABLE_QEDCYL -DENABLE_RADCYL -DENABLE_OVERDENSE -DENABLE_OVERDEN&
   &SE_CYL -DENABLE_NEUTRAL_SPIN -DENABLE_XXFEL -DENABLE_GR",'
write(output_unit,'(A)') '    "F90"  :"gfortran -Wa,-q",'
write(output_unit,'(A)') '    "F90F" :"-pipe -ffree-line-length-none -fno-r&
   &ange-check --openmp -Ofast -march=native -I/opt/homebrew/Cellar/open-mp&
   &i/5.0.1/include -Wl,-flat_namespace -I/opt/homebrew/Cellar/open-mpi/5.0&
   &.1/lib -I/opt/homebrew/opt/hdf5/include",'
write(output_unit,'(A)') '    "CF"   :"-Ofast -march=native -std=c99 -I/opt&
   &/homebrew/Cellar/open-mpi/5.0.1/include -DFORTRANSINGLEUNDERSCORE -DPRE&
   &CISION_DOUBLE -D__MACH_TIMER__",'
write(output_unit,'(A)') '    "cc"   :"gcc",'
write(output_unit,'(A)') '    "LDF"  :" -L/opt/homebrew/opt/hdf5/lib -lhdf5&
   &_fortran -lhdf5 -lz -lm -I/opt/homebrew/Cellar/open-mpi/5.0.1/include -&
   &Wl,-flat_namespace -I/opt/homebrew/Cellar/open-mpi/5.0.1/lib -L/opt/hom&
   &ebrew/Cellar/open-mpi/5.0.1/lib -lmpi_usempif08 -lmpi_usempi_ignore_tkr&
   & -lmpi_mpifh -lmpi  ",'
write(output_unit,'(A)') '   }'
write(output_unit,'(A)') '}'

