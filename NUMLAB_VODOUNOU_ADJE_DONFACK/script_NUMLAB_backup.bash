#!/bin/bash
# Entête correcte pour un script Bash.

########################################
# Ce script réalise une copie de
# votre répertoire M1-SOAC sur la 
# machine CROCO du Laboratoire 
# d'Aérologie.
########################################
USERNAME=$USER
export NOMMACHINE=`more /etc/machine-id`
echo $NOMMACHINE

REPM1SOAC=/home/etudiant/M1-SOAC/

# Sauvegarde des répertoires NUMLAB vers le serveur croco du 
# Laboratoire d'Areologie

echo $USERNAME

# Création de la clef de copie vers croco
# si elle n'existe pas:
FILE=$HOME/.ssh/id_rsa_croco    
if [ -f $FILE ]; then
   echo "security key exists."
else
   echo "security key does not exist : Creation"
   ssh-keygen -N "" -f $HOME/.ssh/id_rsa_croco
   ssh-copy-id -i $HOME/.ssh/id_rsa_croco.pub ens@croco.aero.obs-mip.fr
   ssh-add $HOME/.ssh/id_rsa_croco
fi

# Sur le serveur croco, création du répertoire USER:
ssh -i ~/.ssh/id_rsa_croco ens@croco.aero.obs-mip.fr "mkdir -p NUMLAB_2025-2026/$NOMMACHINE/$USERNAME/"

# Sauvegarde des travaux de TPs sur le serveur croco:
# Attention M1-SOAC créé dans le $HOME.
REPM1SOAC=$HOME/M1-SOAC
if [ -d "$REPM1SOAC" ]; then
   echo "Sauvegarde vers croco.aero.obs-mip.fr...."
   rsync -e"ssh -i ~/.ssh/id_rsa_croco" -urvH --exclude="*Wocean.fr*" $REPM1SOAC ens@croco.aero.obs-mip.fr:NUMLAB_2025-2026/$NOMMACHINE/$USERNAME/
else
   echo "------------------------------------------------------------------"
   echo " le Dossier (repertoire) $REPM1SOAC doit exister"
   echo " Preparation de votre environnment :"
   echo " http://crocow.aero.obs-mip.fr/auclair/WOcean.fr/ENSEIGNEMENT/Pub/Numerique/Html_maps/Numerique_map_main.html"
   echo "-------------------------------------------------------------------"
fi 


