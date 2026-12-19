
add_library(SUPERLU_DIST STATIC
GetDiagU.c
comm.c
ddistribute.c
dgsequ_dist.c
dlangs_dist.c
dlaqgs_dist.c
dldperm_dist.c
dmach_dist.c
dmemory_dist.c
dmyblas2_dist.c
dreadMM.c
dreadhb.c
dreadrb.c
dreadtriple.c
dscatter.c
dsp_blas2_dist.c
dsp_blas3_dist.c
dutil_dist.c
etree.c
get_perm_c.c
mc64ad_dist.c
memory.c
mmd.c
pddistribute.c
pdgsequ.c
pdgsmv.c
pdgsmv_AXglobal.c
pdgsrfs.c
pdgsrfs_ABXglobal.c
pdgssvx.c
pdgssvx_ABglobal.c
pdgstrf.c
pdgstrf2.c
pdgstrs.c
pdgstrs1.c
pdgstrs_Bglobal.c
pdgstrs_lsum.c
pdlangs.c
pdlaqgs.c
pdsymbfact_distdata.c
pdutil.c
psymbfact.c
psymbfact_util.c
pxerr_dist.c
smach_dist.c
sp_colorder.c
sp_ienv.c
static_schedule.c
superlu_grid.c
superlu_timer.c
symbfact.c
util.c
xerr_dist.c
)

# its get_metis has the same name as the get_metis of serial SuperLU 7, which
# OpenSeesSP/MP also link (duplicate symbol): use the name later SuperLU_DIST
# releases use (get_metis_dist in 9.4.0); only called from its own get_perm_c.c
target_compile_definitions(SUPERLU_DIST PRIVATE get_metis=get_metis_dist)

include_directories(${CMAKE_CURRENT_LIST_DIR})
