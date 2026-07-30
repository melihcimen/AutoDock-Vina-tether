# VS11 Phase 1 geometry, pure awk (no Python).
# Pass 1 (FNR==NR): read the K=8 member ids.
# Pass 2: walk the multi-record SDF; for each member record compute
#   (a) its own maximum heavy-atom interatomic distance  = true longest dimension
#   (b) contribute its heavy atoms to the union bounding box
# Emit: target  union_longest_side  max_interatomic  argmax_member
FNR==NR { want[$1]=1; next }

# --- record boundaries -------------------------------------------------------
{ line[++L] = $0 }
END {
  i = 1
  while (i <= L) {
    title = line[i]
    cnt   = line[i+3]
    split(cnt, c, " "); na = c[1] + 0
    if (na <= 0) { i++; continue }
    if (title in want) {
      n = 0
      for (a = 1; a <= na; a++) {
        split(line[i+3+a], f, " ")
        if (f[4] == "H") continue            # heavy atoms only (obrms convention)
        n++; X[n]=f[1]+0; Y[n]=f[2]+0; Z[n]=f[3]+0
        if (!seen) { x0=x1=X[n]; y0=y1=Y[n]; z0=z1=Z[n]; seen=1 }
        if (X[n]<x0)x0=X[n]; if (X[n]>x1)x1=X[n]
        if (Y[n]<y0)y0=Y[n]; if (Y[n]>y1)y1=Y[n]
        if (Z[n]<z0)z0=Z[n]; if (Z[n]>z1)z1=Z[n]
      }
      md = 0
      for (a = 1; a < n; a++) for (b = a+1; b <= n; b++) {
        dx=X[a]-X[b]; dy=Y[a]-Y[b]; dz=Z[a]-Z[b]
        d2 = dx*dx+dy*dy+dz*dz; if (d2 > md) md = d2
      }
      md = sqrt(md)
      printf "MEMBER %s %s %.3f %d\n", T, title, md, n
      if (md > gmax) { gmax = md; garg = title }
      nfound++
    }
    # skip to next record: $$$$ terminator
    j = i
    while (j <= L && line[j] != "$$$$") j++
    i = j + 1
  }
  ex = x1-x0; ey = y1-y0; ez = z1-z0
  u = ex; if (ey>u) u=ey; if (ez>u) u=ez
  printf "TARGET %s union_longest=%.3f max_interatomic=%.3f argmax=%s members_found=%d\n", \
         T, u, gmax, garg, nfound
}
