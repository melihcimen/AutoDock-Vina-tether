# VS11 Phase 1: geometry of the K=8 members AS THE ENGINE SEES THEM (pdbqt atoms,
# i.e. heavy atoms + polar hydrogens -- these are all constrained by the Vina grid).
# One file per member; FILENAME changes mark record boundaries.
/^ATOM|^HETATM/ {
  x = substr($0,31,8)+0; y = substr($0,39,8)+0; z = substr($0,47,8)+0
  if (FILENAME != cur) { flush(); cur = FILENAME; n = 0 }
  n++; X[n]=x; Y[n]=y; Z[n]=z
  if (!seen) { x0=x1=x; y0=y1=y; z0=z1=z; seen=1 }
  if (x<x0)x0=x; if (x>x1)x1=x
  if (y<y0)y0=y; if (y>y1)y1=y
  if (z<z0)z0=z; if (z>z1)z1=z
}
function flush(  a,b,dx,dy,dz,d2,md) {
  if (n <= 1) return
  md = 0
  for (a=1; a<n; a++) for (b=a+1; b<=n; b++) {
    dx=X[a]-X[b]; dy=Y[a]-Y[b]; dz=Z[a]-Z[b]
    d2 = dx*dx+dy*dy+dz*dz; if (d2>md) md=d2
  }
  md = sqrt(md)
  if (md > gmax) { gmax = md; garg = cur }
}
END {
  flush()
  ex=x1-x0; ey=y1-y0; ez=z1-z0
  u=ex; if(ey>u)u=ey; if(ez>u)u=ez
  sub(/.*\//,"",garg); sub(/\.pdbqt$/,"",garg)
  printf "%s union_longest=%.3f cx=%.3f cy=%.3f cz=%.3f max_interatomic=%.3f argmax=%s\n", \
         T, u, (x0+x1)/2, (y0+y1)/2, (z0+z1)/2, gmax, garg
}
