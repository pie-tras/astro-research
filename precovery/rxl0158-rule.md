# RXL0158 in older DECam images: the rule, fixed on 31 December 2026 before any image was listed, copied or opened

## Known beforehand
* Nine Roman positions over 2.0 days. Distance about 56 au. Expected r 25.46 (F106 25.06 + 0.4), 0.6 magnitudes fainter than RXL0182.
* From CADC's list of exposures and the depths met with RXL0182: a body of this brightness should score about 9 in the 2025 season, 7 to 8 in 2024, 11 to 12 in both together, and 5 to 6 in 2014 to 2018.
  A search of one season has to beat about 7.5, so one season is probably not enough. That is why two are searched together.

## Images
Public DECam g, r, i, z images of 30 s or longer, June 2024 to December 2026, that touch the possible paths. The shallowest exposures of each year, which together hold 5% of the information,
are left out. DES DR2 sources brighter than 24.8 are masked.

## Search
1. Every path that the nine positions allow is scored on the 2025 season. Those above a threshold are followed into 2024 with every orbit that keeps to them, and scored on both seasons together.
2. The threshold, the step sizes and any change of the code are settled with artificial bodies and shifted skies only, before the score of the real sky is looked at.
3. One night counts for at most 3.5 sigma. Colors: g-r 0.65, r-i 0.2, r-z 0.3.
4. The whole of step 1 is repeated on 100 shifted skies, 15 to 90 arcsec away, with the best real path blanked.

## What the outcomes mean
* **Candidate:** the joint score beats all 100 shifted skies, each season alone gives at least 3, and g alone and r, i, z together are each above 1.
* **Found:** it is a candidate, and the orbit fitted to Roman, 2025 and 2024, then frozen with its errors doubled, passes on images of 2012 to 2023 that played no part: at most 1 of 1,000 shifted skies
  (60 to 180 arcsec) scores as high. Those images need a second, small copy.
* **Not found:** anything else. 20 artificial bodies at r 25.46 and 20 at 25.16 (in case it is brighter, as RXL0182 was) say what a miss is worth.

All outcomes are reported. Nothing is posted without Alex's yes.

## Settings, fixed on 31 December 2026 before the score of the real sky was computed
* All 1,175 images arrived and were calibrated. 0.4 arcsec per map pixel, 0.8 arcsec between paths, threshold 4.0 in 2025, at most 2,000 paths followed into 2024.
* Added to the masks: every pixel where the other nights of the season together show something above 3 sigma that would give more than 0.7 sigma in that image. This removes stars and galaxies that DES DR2 lacks.
  On shifted skies it cut the scores above 4 of one season from 735 to 50 per million, for 2% of the signal.
* Trial on 10 shifted skies: best joint score 6.57. Of 10 artificial bodies at r 25.46, 10 were found, with scores of 7.5 to 9.9.
