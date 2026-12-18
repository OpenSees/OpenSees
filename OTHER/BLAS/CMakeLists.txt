add_library(BLAS OBJECT)

# sgemm, cgemm, zgemm: reference BLAS (Reference-LAPACK v3.12.0), only for the
# MUMPS low-rank code (lr_common), which references them, when OpenSees uses
# these bundled BLAS/LAPACK instead of a system library

target_sources(BLAS
    PRIVATE
        cgemm.f
        dasum.f
        daxpy.f
        dcopy.f
        ddot.f
        dgbmv.f
        dgeev.f
        dgemm.f
        dgemv.f
        dger.f
        dnrm2.f
        dpotrf.f
        drot.f
        drotg.f
        dscal.f
        dswap.f
        dsymm.f
        dsymv.f
        dsyr2.f
        dsyr2k.f
        dsyr.f
        dsyrk.f
        dtbsv.f
        dtrmm.f
        dtrmv.f
        dtrsm.f
        dtrsv.f
        sgemm.f
        zgemm.f
        dtrtrs.f
        dzasum.f
        dznrm2.f
        icamax.f
        idamax.f
        isamax.f
        izamax.f
)

