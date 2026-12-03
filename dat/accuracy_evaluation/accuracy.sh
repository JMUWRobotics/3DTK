			
#read -p "Path to scan directory: " SCAN_DIR
#echo " "

read -p "Scan directory (~/Schreibtisch/): " LOCAL_DIR
SCAN_DIR="/home/fabia/Schreibtisch/$LOCAL_DIR"
echo " "

read -p "Fractional bits (min max): " MINDIGITS MAXDIGITS
echo " "
 
#read -p "Word length fixed_val: " FIXED_WORD_LENGTH 
#echo " "

#read -p "Word length fixed_small_val: " FIXED_SMALL_WORD_LENGTH 
#echo " "

read -p "Int word length fixed_val: " FIXED_INT_WORD_LENGTH 
echo " "

read -p "Int word length fixed_small_val: " FIXED_SMALL_INT_WORD_LENGTH 
echo " "

DIR="$SCAN_DIR/int${FIXED_INT_WORD_LENGTH}_smallint${FIXED_SMALL_INT_WORD_LENGTH}_fractional${MINDIGITS}-${MAXDIGITS}"
mkdir -p "$DIR"

 DIGITS=$MINDIGITS
 
cd ~/Schreibtisch/3DTK/.build
./../bin/slam6D -a 6 "$SCAN_DIR"
cp "$SCAN_DIR"/scan*.frames "$DIR"	

cd "$SCAN_DIR"




for((DIGITS; DIGITS <= MAXDIGITS; DIGITS += 1))
do
	FIXED_WORD_LENGTH=$((FIXED_INT_WORD_LENGTH+DIGITS))
	FIXED_SMALL_WORD_LENGTH=$((FIXED_SMALL_INT_WORD_LENGTH+DIGITS))
	
	cd ~/Schreibtisch/3DTK/.build

	cmake .. -DFIXED_WORD_LENGTH=$FIXED_WORD_LENGTH -DFIXED_SMALL_WORD_LENGTH=$FIXED_SMALL_WORD_LENGTH \
	-DFIXED_INT_WORD_LENGTH=$FIXED_INT_WORD_LENGTH -DFIXED_SMALL_INT_WORD_LENGTH=$FIXED_SMALL_INT_WORD_LENGTH

	if ! make icpFixpoint -j
	then
	echo "Build failed"
	exit 1
	fi
	echo " "

	#./../bin/icpFixpoint "$SCAN_DIR"  | tee degrees.txt
	./../bin/icpFixpoint "$SCAN_DIR" 
	for FRAME in "$SCAN_DIR"/fix_scan*.frames
	do
	[ -e "$FRAME" ] || continue

	FILENAME=$(basename "$FRAME")
	cp "$FRAME" "$DIR/${DIGITS}${FILENAME}"
	done

done
cd ~/Schreibtisch/3DTK/dat/accuracy_evaluation

python3 accuracy_evaluation.py -d "$DIR" -m accuracy --mean --median
#python3 accuracy_evaluation.py -d "$DIR" -m icp2icp --mean --median	

cd ~/Schreibtisch/3DTK/.build                                                  
				
