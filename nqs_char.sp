* NQS Preisach FeCap transient characterization.
* HSPICE should run this file directly from hspice/NQS_pfecap.

.option post=2 nomod accurate
.hdl "pfecap.va"

.param AREA=1e-12
.param VMAX=3

VDRV top 0 PWL(0us -3 0.5us -3 1.5us 3 2.5us -3 3.5us 3 4.5us -3)
XFE top 0 pfecap area=AREA nqs_order=2 omega0=12e6 zeta=3.0 tau=80n gleak=1e-12

.tran 1n 4.5us
.print tran V(top) I(VDRV)
.measure tran IPEAK_POS MAX I(VDRV) FROM=0.5us TO=1.8us
.measure tran IPEAK_NEG MIN I(VDRV) FROM=1.8us TO=2.8us

.end
