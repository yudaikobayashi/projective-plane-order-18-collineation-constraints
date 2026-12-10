# second pass: cubes with survivors of the first pass, all third rows (cheap ones first). usage: surv.sh KIDX TAG ROWS NODELIM
K=$(sed -n $(($1+1))p ../o19rK/K_r4_all.txt | cut -d' ' -f2)
awk '$3>0 || $4>0 {print $1}' runs/$2_w*.txt | while IFS=: read a b; do
  echo "cube $a:$b"; ./cf.exe $K 15 16 one $a $b rows=$3 nodelim=$4 2>/dev/null | grep -E "SURV|unknown\)|^cube"
done
