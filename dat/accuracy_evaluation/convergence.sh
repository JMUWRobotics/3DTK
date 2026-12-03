			
#read -p "Path to scan directory: " SCAN_DIR
#echo " "

read -p "Scan directory (~/Schreibtisch/): " LOCAL_DIR
SCAN_DIR="/home/fabia/Schreibtisch/$LOCAL_DIR"
echo " "

#read -p "Word length fixed val (min max): " MIN_FIXED_WORD_LENGTH MAX_FIXED_WORD_LENGTH
#echo " "

#read -p "Word length fixed_small_val (min max): " MIN_FIXED_SMALL_WORD_LENGTH MAX_FIXED_SMALL_WORD_LENGTH 
#echo " "

read -p "Int word length fixed_val (min max): " MIN_FIXED_INT_WORD_LENGTH MAX_FIXED_INT_WORD_LENGTH
echo " "

read -p "Int word length fixed_small_val (min max): " MIN_FIXED_SMALL_INT_WORD_LENGTH MAX_FIXED_SMALL_INT_WORD_LENGTH
echo " "

read -p "Fractional bits fixed val: (min max)" MIN_FRAC_FIXED MAX_FRAC_FIXED
echo " "

read -p "Fractional bits fixed small val: (min max)" MIN_FRAC_SMALL_FIXED MAX_FRAC_SMALL_FIXED

# Ordnername: int min-max_small int min-max_ fractional min-max_fractional small min-max 
COLLECTED_DIR="$SCAN_DIR/${MIN_FIXED_INT_WORD_LENGTH}-${MAX_FIXED_INT_WORD_LENGTH}_${MIN_FIXED_SMALL_INT_WORD_LENGTH}-${MAX_FIXED_SMALL_INT_WORD_LENGTH}_${MIN_FRAC_FIXED}-${MAX_FRAC_FIXED}_${MIN_FRAC_SMALL_FIXED}-${MAX_FRAC_SMALL_FIXED}"
mkdir -p "$COLLECTED_DIR"

#FIXED_WORD_LENGTH=$MIN_FIXED_WORD_LENGTH
cd "$SCAN_DIR"


for((FIXED_INT_WORD_LENGTH=MIN_FIXED_INT_WORD_LENGTH; FIXED_INT_WORD_LENGTH <= MAX_FIXED_INT_WORD_LENGTH; FIXED_INT_WORD_LENGTH ++))
do
	DIR1="fixed_int_word_length_$FIXED_INT_WORD_LENGTH"
	mkdir -p "$DIR1"
	cd "$DIR1"
	
	for((FRAC_FIXED=MIN_FRAC_FIXED; FRAC_FIXED <= MAX_FRAC_FIXED; FRAC_FIXED ++))
	do
			DIR2="fractional_bits_$FRAC_FIXED"
			mkdir -p "$DIR2"
			cd "$DIR2"
			
			FIXED_WORD_LENGTH=$((FIXED_INT_WORD_LENGTH + FRAC_FIXED))
			for((FIXED_SMALL_INT_WORD_LENGTH=MIN_FIXED_SMALL_INT_WORD_LENGTH; FIXED_SMALL_INT_WORD_LENGTH <= MAX_FIXED_SMALL_INT_WORD_LENGTH; FIXED_SMALL_INT_WORD_LENGTH ++))
			do
				DIR3="fixed_small_int_word_length_$FIXED_SMALL_INT_WORD_LENGTH"
				mkdir -p "$DIR3"
				cd "$DIR3"
			
				for((FRAC_SMALL_FIXED=MIN_FRAC_SMALL_FIXED; FRAC_SMALL_FIXED <= MAX_FRAC_SMALL_FIXED; \
				FRAC_SMALL_FIXED ++))
				do
				
				FIXED_SMALL_WORD_LENGTH=$((FIXED_SMALL_INT_WORD_LENGTH + FRAC_SMALL_FIXED))
				
				DIR4="fractional_bits_$FRAC_SMALL_FIXED"
				mkdir -p "$DIR4"
				
				cd ~/Schreibtisch/3DTK/.build
				
				cmake .. -DFIXED_WORD_LENGTH=$FIXED_WORD_LENGTH -DFIXED_SMALL_WORD_LENGTH=$FIXED_SMALL_WORD_LENGTH \
				-DFIXED_INT_WORD_LENGTH=$FIXED_INT_WORD_LENGTH -DFIXED_SMALL_INT_WORD_LENGTH=$FIXED_SMALL_INT_WORD_LENGTH
				
				if ! make icpFixpoint -j
				then
				echo "Build failed"
				exit 1
				fi
				
				
				echo " "
				
				DIR="$SCAN_DIR/$DIR1/$DIR2/$DIR3/$DIR4"
				
				echo "$DIR"
				echo " "
				
				./../bin/icpFixpoint "$SCAN_DIR"
				./../bin/slam6D -a 6 "$SCAN_DIR" 
				

				
				cp "$SCAN_DIR"/fix_scan*.frames "$DIR"
				cp "$SCAN_DIR"/scan*.frames "$DIR"	
				
				cd ~/Schreibtisch/3DTK/dat/accuracy_evaluation

				python3 accuracy_evaluation.py -d "$DIR" -m convergence
				
				for PLOT in "$DIR"/scan*_convergence.jpeg
				do
				[ -e "$PLOT" ] || continue
				
				FILENAME=$(basename "$PLOT")
				SCAN_NUMBER=${FILENAME#scan}
				SCAN_NUMBER=${SCAN_NUMBER%_convergence.jpeg}
				
				NEW_FILENAME="${FIXED_INT_WORD_LENGTH}_${FRAC_FIXED}_${FIXED_SMALL_INT_WORD_LENGTH}_${FRAC_SMALL_FIXED}_scan${SCAN_NUMBER}.jpeg"
				cp "$PLOT" "$COLLECTED_DIR/$NEW_FILENAME"
				done
				
				
				cd "$SCAN_DIR/$DIR1/$DIR2/$DIR3"

			done
			cd "$SCAN_DIR/$DIR1/$DIR2"
		done
		cd "$SCAN_DIR/$DIR1"
	done	
	cd "$SCAN_DIR"
done
cd ~/Schreibtisch/3DTK/.build                                                  
				
