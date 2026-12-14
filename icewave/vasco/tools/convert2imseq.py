#%%

video_file = f"C:/Users/Vasco Zanchi/Desktop/piv_brazilian_test/P1047763/P1047763.MP4"
output_dir = f"C:/Users/Vasco Zanchi/Desktop/piv_brazilian_test/P1047763/image_sequence/"

import cv2
import os

def extract_imgseq_from_mp4(video_file, output_dir):
    os.makedirs(output_dir, exist_ok=True)

    vidcap = cv2.VideoCapture(video_file)            # open the file
    if not vidcap.isOpened():
        print(f"cannot open {video_file}")
        return

    fps = vidcap.get(cv2.CAP_PROP_FPS)
    print("frame rate :", fps)

    count = 0
    while True:
        success, image = vidcap.read()               # read each frame
        if not success or image is None:            # end of stream
            break

        fname = os.path.join(output_dir, f"frame{count:04d}.jpg")
        cv2.imwrite(fname, image)

        if cv2.waitKey(1) == 27:                    # escape to quit
            break
        count += 1

    vidcap.release()
    print(f"extracted {count} frames into {output_dir}")

extract_imgseq_from_mp4(video_file, output_dir)

# %%
