#!/bin/bash
# Arm C, iki AYAR DUGMESIYLE: `--tether_resolve_tol` ve `--scaffold_strict`.
# CPU motoru, `armC_engine.sh cpu` ile BIREBIR AYNI tarif (exhaustiveness 16,
# --cpu 6, tether_k 5, tether_tol 0.5), because the control measurement is already
# present in the published arm C CSV (315 cells, 300 ok + 15 refused).
# Ayni tarifi kullanmak karsilastirmayi birebir kilar.
#
# Niye CPU: 23 Kasim'da makine yeni cekirdege (7.0.0-44) yeniden baslatildi ve
# the NVIDIA driver is not installed for that kernel, so `nvidia-smi` cannot reach it,
# /dev/dxg ve libcuda.so yok, motor `cudaErrorNoDevice` ile cikiyor. Arm C'nin
# karari zaten uc motorda AYNI (HEADLINE §9.3.1: 63 ligandda 0 ayrisma) ve
# the resolution decision is deterministic and taken BEFORE the search, so the CPU
# is a valid environment for this measurement.
#
# Niye ayri bir betik: `armC_engine.sh` iki dugmeyi de gecirmiyor ve onu
# degistirmek 40'tan fazla kayitli iddiayi askiya dusururdu. Bu betik KENDI
# CSV'sine yazar ve CSV'de dugme degerlerini KOLON olarak tasir, yani sonuclar
# varsayilan kosuyla karisamaz.
#
# usage: RESOLVE_TOL=0.5 SCAFFOLD_STRICT=1 armC_knobs.sh <cluster>
set +u
HERE=$(cd "$(dirname "$0")" && pwd)
F=$HOME/Desktop/tether/forum
SP=${SP:-$F/data/wave4}
B=${B:-$SP/stage}; W=${W:-$SP/vs14}
E=${CHEM_BIN:-$HOME/vs6env/bin}
V=${VINA:-$HERE/../build/linux/release/vina}
EXH=${EXH:-16}
TK=${TK:-5}; TTOL=${TTOL:-0.5}
NCPU=${NCPU:-6}
RESOLVE_TOL=${RESOLVE_TOL:-0.3}
SCAFFOLD_STRICT=${SCAFFOLD_STRICT:-0}
TAG="t${RESOLVE_TOL}_s${SCAFFOLD_STRICT}_k${TK}"
mkdir -p "$W"
CSV=${CSV:-$W/armC_knobs.csv}
SEEDS=${SEEDS:-"42 7 1234 99 2718"}
T=$1
D=$B/$T
CORE=$D/cores/cluster_0_rigidcore.mol2
BOXFILE=${BOXFILE:-$HERE/definitions/tight_boxes.txt}
read -r _ CX CY CZ SZ < <(awk -v t="$T" '$1==t{print}' "$BOXFILE")
[ -n "$SZ" ] || { echo "$T: kutu yok"; exit 1; }

M1=$(head -1 "$D/c0_members.txt")
DOCKSET=$(tail -n +2 "$D/c0_members.txt")
STRICT_FLAG=""
[ "$SCAFFOLD_STRICT" = "1" ] && STRICT_FLAG="--scaffold_strict"

# SEMA KORUMASI: `tether_k` kolonu 25 Kasim'da eklendi. Bu kolonu tasimayan ESKI
# bir CSV'ye yazmak satirlari 11 kolonlu basliga 12 kolonla eklerdi -- dosyayi sessizce
# would corrupt it. The header is checked and a mismatch is refused.
HDR="cluster,member_stem,seed,whole_molecule_rmsd,affinity,resolved,status,resolve_tol,scaffold_strict,scaffold_rmsd,matched_atoms,tether_k"

# --- CSV YAZIMLARI ARTIK KILITLI (25 Kasim, codex/BULGULAR.md §F3) --------------
# Olculen kusur: asagidaki `flock` YALNIZCA prep adimini ($RD/.done) koruyordu.
# Basligin yazimi, `>> "$CSV"` eklemeleri ve en tehlikelisi
# `awk ... > "$CSV.tmp" && mv "$CSV.tmp" "$CSV"` yeniden-yazimi KILITSIZDI. Iki
# instance runs against the same CSV in parallel, that `mv` discards the rows the
# SESSIZCE siler -- "dogru komut, sessiz yanlis cevap" sinifinin ta kendisi.
# Also `$CSV.tmp` was a FIXED path, so two instances shared one temporary file.
CSVLOCK="$CSV.lock"
: > "$CSVLOCK" 2>/dev/null || true

csv_append() {  # csv_append <row>
  ( flock 8; printf '%s\n' "$1" >> "$CSV" ) 8>"$CSVLOCK"
}

csv_hucre_sil() {  # csv_hucre_sil <cluster> <seed> <tol> <strict> <tk>
  # Used to drop a partial cell and measure it again. The temp file is PROCESS-SPECIFIC.
  local tmp="$CSV.tmp.$$"
  ( flock 8
    awk -F, -v c="$1" -v s="$2" -v tl="$3" -v st="$4" -v tk="$5" \
      'NR==1 || !($1==c && $3==s && $8==tl && $9==st && $12==tk)' "$CSV" > "$tmp" \
      && mv "$tmp" "$CSV" || rm -f "$tmp"
  ) 8>"$CSVLOCK"
}

# Baslik kontrolu + yazimi da kilitli ve kilit ICINDE yeniden kontrol ediliyor:
# so two instances cannot both see "no file" and write two headers.
( flock 8
  if [ -s "$CSV" ]; then
    if [ "$(head -1 "$CSV")" != "$HDR" ]; then
      echo "RED: $CSV eski semayi tasiyor (tether_k kolonu yok)." >&2
      echo "     Farkli bir CSV verin: CSV=<yol> ... armC_knobs.sh" >&2
      exit 2
    fi
  else
    echo "$HDR" > "$CSV"
  fi
) 8>"$CSVLOCK" || exit 2

# --- referanslar: dugmeye gore BIR KEZ kurulur (seedden bagimsiz) -------------
# SCAFFOLD_STRICT changes the alignment match, so it can affect EVERY ligand and not
# only lig_21. The alignment RMSD and the matched atom count are written to the CSV so
# "bedel" olculebilsin (tahmin T5 tam bunu sinar).
RD=$D/knob_ref_$TAG; LD=$D/knob_lig_$TAG
if [ ! -s "$RD/.done" ]; then
  mkdir -p "$D/.locks"
  (
    flock 9
    if [ ! -s "$RD/.done" ]; then
      rm -rf "$RD" "$LD"; mkdir -p "$RD" "$LD"
      AN=$W/an_${T}_$TAG.mol2; : > "$AN"
      for m in $DOCKSET; do /bin/cat "$D/mol2/$m.mol2" >> "$AN"; done
      $V --prepare_tether --prepare_batch --ref "$D/mol2/$M1.mol2" --analogs "$AN" \
         --scaffold_mol2 "$CORE" $STRICT_FLAG --out_dir "$RD" > "$RD/prep.log" 2>&1
      for m in $DOCKSET; do
        [ -s "$RD/$m.mol2" ] || continue
        $E/obabel "$RD/$m.mol2" -O "$LD/$m.sdf" >/dev/null 2>&1
        $E/python $E/mk_prepare_ligand.py -i "$LD/$m.sdf" -o "$LD/$m.pdbqt" >/dev/null 2>&1
        rm -f "$LD/$m.sdf"; [ -s "$LD/$m.pdbqt" ] || rm -f "$LD/$m.pdbqt"
      done
      touch "$RD/.done"
    fi
  ) 9>"$D/.locks/knob_$TAG.lock"
fi

# C-4 kapisi: red TUM hucreyi gorunmez kilmasin (olcut 7).
if ! bash "$HERE/check_box.sh" "$SZ" "$LD"/*.pdbqt > "$D/boxgate_$TAG.log" 2>&1; then
  for S in $SEEDS; do
    have=$(awk -F, -v c="$T" -v s="$S" -v tl="$RESOLVE_TOL" -v st="$SCAFFOLD_STRICT" -v tk="$TK" \
           'NR>1 && $1==c && $3==s && $8==tl && $9==st && $12==tk' "$CSV" | wc -l)
    [ "$have" -gt 0 ] && continue
    for m in $DOCKSET; do
      csv_append "$T,$m,$S,NA,NA,NA,box_gate_refused,$RESOLVE_TOL,$SCAFFOLD_STRICT,NA,NA,$TK"
    done
  done
  echo "$T $TAG BOX GATE REFUSED -- kayit dusuldu"
  exit 0
fi

BOXA=(--center_x "$CX" --center_y "$CY" --center_z "$CZ" --size_x "$SZ" --size_y "$SZ" --size_z "$SZ")

for S in $SEEDS; do
  have=$(awk -F, -v c="$T" -v s="$S" -v tl="$RESOLVE_TOL" -v st="$SCAFFOLD_STRICT" -v tk="$TK" \
         'NR>1 && $1==c && $3==s && $8==tl && $9==st && $12==tk' "$CSV" | wc -l)
  if [ "$have" -ge 7 ]; then echo "$T $TAG seed=$S complete -- skip"; continue; fi
  if [ "$have" -gt 0 ]; then
    csv_hucre_sil "$T" "$S" "$RESOLVE_TOL" "$SCAFFOLD_STRICT" "$TK"
    echo "$T $TAG seed=$S PARTIAL ($have) -- dropped, redoing"
  fi
  O=$D/knob_out_${TAG}_$S; rm -rf "$O"; mkdir -p "$O"

  for m in $DOCKSET; do
    # alignment residual and matched atom count, taken from prep.log
    PL=$(grep -oE "\[ok\] +$m +scaffold RMSD [0-9.]+ A( \(partial [0-9]+/[0-9]+\))?" "$RD/prep.log" | head -1)
    SR=$(printf '%s' "$PL" | grep -oE 'RMSD [0-9.]+' | awk '{print $2}'); [ -n "$SR" ] || SR=NA
    MA=$(printf '%s' "$PL" | grep -oE 'partial [0-9]+/[0-9]+' | awk '{print $2}'); [ -n "$MA" ] || MA=full
    RES=no; [ -s "$RD/${m}_ref.txt" ] && RES=yes
    LG=$LD/$m.pdbqt
    if [ ! -s "$LG" ] || [ ! -s "$RD/${m}_ref.txt" ]; then
      csv_append "$T,$m,$S,NA,NA,$RES,unaligned_scaffold,$RESOLVE_TOL,$SCAFFOLD_STRICT,$SR,$MA,$TK"
      continue
    fi
    LOG=$O/${m}.log
    "$V" --receptor "$D/receptor.pdbqt" --ligand "$LG" --out "$O/${m}_out.pdbqt" \
         "${BOXA[@]}" --tether_reference "$RD/${m}_ref.txt" \
         --tether_k "$TK" --tether_tol "$TTOL" --tether_resolve_tol "$RESOLVE_TOL" \
         --exhaustiveness "$EXH" --seed "$S" --cpu "$NCPU" > "$LOG" 2>&1
    P=$O/${m}_out.pdbqt
    if [ ! -s "$P" ]; then
      # ERROR ile FAIL'i AYIRMAK zorunlu (olcut C-1). Ilk surumum CUDA surucu
      # hatasini `skipped_unresolved` diye yaziyordu -- yani altyapi hatasini
      # as if it were a measurement. An anchor refusal is recognised ONLY by its own
      # her baska hata `engine_error`dir ve analiz araclari paydadan duser.
      st=engine_error
      if grep -qE 'has no movable ligand atom within' "$LOG"; then st=skipped_unresolved
      elif grep -qiE 'is ambiguous' "$LOG"; then st=skipped_ambiguous
      elif grep -qE 'CUDA|cudaError|OpenCL|clCreate' "$LOG"; then st=engine_error
      elif grep -qE 'Could not find any conformations completely within the search space' "$LOG"; then st=no_conformation
      fi
      csv_append "$T,$m,$S,NA,NA,$RES,$st,$RESOLVE_TOL,$SCAFFOLD_STRICT,$SR,$MA,$TK"
      continue
    fi
    aff=$(awk '/^REMARK VINA RESULT/{print $4; exit}' "$P")
    $E/obabel "$P" -O "$O/${m}_top.mol2" -f 1 -l 1 >/dev/null 2>&1
    wm=$($E/obrms -f "$D/sdf/${m}.sdf" "$O/${m}_top.mol2" 2>/dev/null | awk '{print $NF; exit}')
    [ -n "$wm" ] || wm=NA
    # --- obrms 'inf'/'nan' BIR OLCUM DEGILDIR (W7 duzeltmesi, 27 Kasim) ----------
    # Olculen kusur: `obrms` graf eslestiremedigi zaman CIKIS KODU 0 ile "inf" basar.
    # ptp1b/lig_23476 bir makrosiklus; Meeko iki sanal halka-kapama atomu (G0) yaziyor,
    # obabel turns them into Du and obrms cannot match the graph. This line used to write
    # ve `rmsd=inf` yaziyordu; her analiz araci `inf <= 2.0 -> False` diyerek BICIM
    # HATASINI docking basarisizligi sayiyordu (olcut C-1: ERROR != FAIL) -- dort
    # 20 cells in published CSVs. The status no longer lies.
    # NOT: analiz araclarinin DROP kumelerine `rmsd_error` EKLENMEDI; yani bu hucreler
    # hala paydada ve basarisiz sayilir. Fark: artik GORUNUR. Paydadan dusurme karari
    # must be a separate, deliberate decision (see benchmark/HEADLINE.md).
    ST_RMSD=ok
    case "$wm" in
      inf|-inf|nan|NaN|INF|NA) ST_RMSD=rmsd_error;;
    esac
    csv_append "$T,$m,$S,$wm,$aff,$RES,$ST_RMSD,$RESOLVE_TOL,$SCAFFOLD_STRICT,$SR,$MA,$TK"
  done
  echo "$T $TAG seed=$S done"
done
