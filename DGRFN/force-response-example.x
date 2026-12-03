cp earth.modelHOMO-radius=600 earth.model

wave0f-2dep << ! > /dev/null
6000 
19.
29. 29.01
0.07
256 
!

#Do the first depth from wave0f-2dep
date > wave1fr.log
ln -sf wave0.out-dep1 wave0.out

wave1f << ! > /dev/null
0.7
1
0. 0. 0.001 180. 0. 0. 1.e+14
3 
0. 0.1694
0. 0.2767
0. 0.37897
!
mv wave1f.out_strains wave1f.outng=1_strains_Z
mv wave1f.outxyz wave1f.outng=1_xyz_Z

wave1f << ! > /dev/null
0.7
1
0. 0. 0.001 180. 0. 1.e+14 0.
3 
0. 0.1694
0. 0.2767
0. 0.37897
!
mv wave1f.out_strains wave1f.outng=1_strains_E
mv wave1f.outxyz wave1f.outng=1_xyz_E

