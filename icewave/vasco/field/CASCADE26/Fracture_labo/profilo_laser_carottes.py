#%%
import cv2
import numpy as np
import matplotlib.pyplot as plt
import os
import glob

# --- Paramètres à modifier ---
"""base = "C:/Users/Vasco Zanchi/Desktop/CASCADE26/data/1107/test_profilo_carotte_cassee/test2/"   # dossier contenant les images
istart = 340                              # première image (ex: 1 -> 0001.tiff)
iend   = 440                            # dernière image
"""
base = r"C:\Users\Vasco Zanchi\Desktop\CASCADE26\data\1108\camera\profilo_sample2"
istart = 350
iend= 550

# %%
def open_image(img_path):
    
    img = cv2.imread(img_path, cv2.IMREAD_UNCHANGED)

    # Conversion en niveaux de gris si l'image est en couleur
    if len(img.shape) == 3:
        gray = cv2.cvtColor(img, cv2.COLOR_BGR2GRAY)
    else:
        gray = img

    return gray

def liste_fichiers(dossier, istart, iend):
    """Retourne la liste des fichiers de `dossier` dont le nom finit par
    0001.tiff, 0002.tiff, ... entre istart et iend."""
    fichiers = []
    for i in range(istart, iend + 1):
        suffixe = f"{i:04d}.tiff"
        matches = glob.glob(os.path.join(dossier, f"*{suffixe}"))
        if matches:
            fichiers.append(matches[0])   # un seul fichier par suffixe
        else:
            print(f"Aucun fichier pour le suffixe : {suffixe}")
    return fichiers

# %%


img = open_image(img_path=r"C:\Users\Vasco Zanchi\Desktop\CASCADE26\data\1107\test_profilo_carotte_cassee\test2\Basler_acA2040-90um__23029848__20261107_124626682_0393.tiff")


# %%
plt.figure()
plt.imshow(img)
plt.show()
# %%
ARGMAXS = np.argmax(img, axis=1)
%matplotlib qt
plt.figure()
plt.plot(ARGMAXS, '.')
plt.show()



#%% cross corr avec gaussienne


def extract_profile_gaussianblur(img, sigma=20):
    x = np.arange(img.shape[1], dtype=np.float32)
    gauss = np.exp(-0.5 * ((x - x.mean()) / sigma) ** 2)
    gauss /= gauss.sum()                      # noyau normalisé
    kernel = gauss.reshape(1, -1)             # noyau 1D horizontal

    # Corrélation de chaque ligne avec la gaussienne
    corr = cv2.filter2D(img.astype(np.float32), -1, kernel, borderType=cv2.BORDER_REFLECT)

    # Position du pic de corrélation pour chaque ligne -> profil
    profile = np.argmax(corr, axis=1)

    return profile

profile = extract_profile_gaussianblur(img, sigma=20)


PROFILES = np.zeros((iend-istart+1, img.shape[1]))

list_imgs = liste_fichiers(dossier=base, istart=istart, iend=iend)

for i in range(PROFILES.shape[0]):
    img = open_image(list_imgs[i])
    prof = extract_profile_gaussianblur(img, sigma=20)
    PROFILES[i, :] = prof


#%%



profile_ref_regular = PROFILES[:,880]

PROFILES_new = PROFILES - np.mean(PROFILES[:,850:1250], axis=1, keepdims=True)

#PROFILES_new = PROFILES - np.tile(profile_ref_regular, (PROFILES.shape[0],PROFILES.shape[1]))

plt.figure()
plt.imshow(PROFILES_new, aspect='auto', vmin=-5, vmax=5)
plt.colorbar()
plt.show()


plt.figure()
plt.plot(PROFILES[:,1500])
plt.show()


n_images, n_cols = PROFILES_new.shape
Y, X = np.meshgrid(PROFILES[:,1500], np.arange(n_cols), indexing='ij')
# -> X et Y ont exactement la forme de PROFILES_new : (n_images, n_cols)

Z = PROFILES_new

fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')
sc = ax.scatter(X, Y, Z, c=Z, cmap='viridis', s=5, vmin=-5, vmax=5)
ax.set_xlabel('x (pixel)')
ax.set_ylabel('y (n° image)')
ax.set_zlabel('z (profil centré)')

ax.set_xlim(800,1300)
ax.set_ylim(1580,1740)
plt.colorbar(sc, ax=ax, shrink=0.6)
plt.show()
# %%
plt.figure()
plt.pcolormesh(X, Y, Z, shading='gouraud', vmin=-20, vmax=20, cmap='seismic')
plt.colorbar()

plt.xlim(700,1500)
plt.ylim()
plt.ylim(850,1750)
plt.show()
# %%
