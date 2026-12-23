#!/bin/bash
# Entête correcte pour un script Bash.

# Copie des repertoires NUMLAB depuis le serveur croco du 
# Laboratoire d'Areologie:

echo $USERNAME
export NOMMACHINE=`more /etc/machine-id`
echo $NOMMACHINE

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

# Une première sauvegarde existe, on la copie dans le répertoire M1-SOAC: 
REPM1SOAC=$HOME/M1-SOAC
rsync -urvH --exclude="*Wocean.fr*" ens@croco.aero.obs-mip.fr:NUMLAB_2025-2026/$NOMMACHINE/$USERNAME/*  $REPM1SOAC/
