#!/bin/bash

###############################
#          HPC setup          #
###############################

## Uncomment this part if you intend to use GPUs
##SBATCH --partition gpu
##SBATCH --gres gpu:1
##SBATCH --gres-flags enforce-binding

## Find your available projects with 'Sproject'
##SBATCH --account project_id

#SBATCH --mail-type ALL 
##SBATCH --mail-user firstname.surname@unil.ch
## Note: be careful, if your job sends a lot of notifications, it will spam your inbox

## Choose paths/names of output (stdout) and error (stderr) logs
#SBATCH --output /work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/rstudio_server_logs/interactive.out
#SBATCH --error /work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/rstudio_server_logs/interactive.err

#SBATCH --time=3:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=32gb


<<disclaimer
This script is adapted from the following sources:
1. https://rocker-project.org/use/singularity.html
2. https://support.posit.co/hc/en-us/articles/218417097-Filling-up-the-home-directory-with-RStudio-Server
3. https://divingintogeneticsandgenomics.rbind.io/post/run-rstudio-server-with-singularity-on-hpc/

It is primarily used to RStudio Server or Jupyter Lab over high performance clusters, either directly on the login node (not recommended), an interactive node, or with sbatch.

Usage:
1. Edit 'User setup' section properly.
2. Run this script:
    - On the login node:
    sh /path/to/this/script [OPTIONS]
    - On an interactive node:
    salloc --partition=interactive sh /path/to/this/script [OPTIONS]
    - As an sbatch job:
    sbatch /path/to/this/script [OPTIONS]
    In this case, do not forget to edit 'HPC setup' section
disclaimer


##############################
#         User setup         #
##############################

# Default path to singularity image
# Can be overridden by providing an argument to [ -i | --image ]
IMAGE=/work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/arthur_patch_4.4.2.sif

# Singularity name to be loaded from module
# Leave blank to skip loading
SINGULARITY_NAME=singularityce

# Choice of software to run. Available values:
# 'r': invoke RStudio Server
# 'py': invoke Jupyter Lab
# Can be overridden by providing an argument to [ -m | --mode ]
MODE=r

# Working directory on server
# Can be overridden by providing an argument to [ --cwd ]
WORK_DIR=/work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/

# Whether to invoke Jupyter Lab from virtual environment 'base'.
# Available values:
# 'mamba': use `mamba` to activate the virtual environment.
# 'conda': use `conda` to activate the virtual environment.
# 'none': do not use any virtual environment.
# Can be overridden by providing an argument to [ -v | --virtual ].
VIRT_CMD=mamba

# Array of directories to bind to the container
# Each element should be in the following form: LOCAL_DIR:SINGULARITY_DIR
BIND_DIR=( /scratch /work /data /archive )

# Array of directories for user-installed R libraries
# If not provided, a subdirectory named "rocker-rstudio" will be created under $HOME/R
R_LIBS_USER_DFLT=/work/PRTNR/CHUV/DIR/rgottar1/single_cell_all/users/avincens/rocker-rstudio

# Directory for user-specific data files
# Leave blank to use the default path (`$HOME/.local/share`)
XDG_DATA_HOME=


###############################
#         Do not edit         #
###############################

# Help message.
help()
{
    echo "Usage: [ -m | --mode MODE ] [ -i | --image IMAGE ] [ --rlibs DIRS ] [ --cwd DIR ] [ -v | --virtual CMD ] [ -h | --help ]
        -m, --mode MODE: invoke either RStudio Server with 'r' or Jupyter Lab with 'py'. Default: 'r'
        -i, --image IMAGE: singularity image to use. If provided, supersedes default singularity image. Default: '/work/PRTNR/CHUV/DIR/rgottar1/single_cell_all/containers/skang/rserver.sif'
        --rlibs DIRS: directories to R user-installed libraries, separated by colon(:). Default: '$HOME/R/rocker-rstudio'
        --cwd DIR: working directory. Default: current working directory
        -v,--virtual CMD: only valid if -m|--mode is 'py'. Activate virtual environment with 'conda' or 'mamba'. Do not activate any environment  'none'. Default: 'mamba'
        -h,--help: print this message.
        "
    
    exit "$1"
}

# Allowed command line arguments.
SHORT_OPTS=m:,i:,v:,h
LONG_OPTS=mode:,image:,rlibs:,cwd:,virtual:,help
OPTS=$(getopt -n server --options $SHORT_OPTS --longoptions $LONG_OPTS -- "$@")
eval set -- "$OPTS"

# Process command line arguments.
while :
do
    case "$1" in

        -m | --mode)
            case "$2" in

                r)
                    MODE=r
                    ;;

                py)
                    MODE=py
                    ;;

                *)
                    echo "Invalid value for -m, --mode: $2" 1>&2
                    help 1
                    ;;

            esac
            shift 2
            ;;

        -i | --image)
            IMAGE="$2"
            shift 2
            ;;
        
        --rlibs)
            R_LIBS_USER_CMD="$2"
            shift 2
            ;;
        
        --cwd)
            WORK_DIR="$2"
            shift 2
            ;;
        

        -v | --virtual)
            case "$2" in

                mamba)
                    VIRT_CMD=mamba
                    ;;

                conda)
                    VIRT_CMD=conda
                    ;;

                none)
                    VIRT_CMD=none
                    ;;

                *)
                    echo "Invalid value for -v, --virtual: $2" 1>&2
                    help 1
                    ;;

            esac
            shift 2
            ;;

        -h | --help)
            help 0
            ;;

        --)
            shift;
            break
            ;;

        *)
            echo "Unknown option: $1" 1>&2
            help 1
            ;;

    esac
done

# Check if IMAGE is defined or the singularity image file exists.
if [ -z "$IMAGE" ]; then
    printf 'Error: no singularity image is provided\n' 1>&2
    help 1
elif [ ! -f "$IMAGE" ]; then
    printf 'Error: image does not exist: %s\n' "${IMAGE}" 1>&2
    help 1
else
    printf 'Using image at: %s\n' "${IMAGE}" 2>&1
fi

# Check if MODE is defined.
if [ -z "$MODE" ]; then
    printf 'Warning: invoke RStudio Server\n' 1>&2
    MODE=r
elif [ "$MODE" != "r" ] && [ "$MODE" != "py" ]; then
    printf 'Error: unknown mode: %s\n' "${MODE}" 1>&2
    help 1
fi

# Check if R_LIBS_USER_CMD or R_LIBS_USER_DFLT is defined.
R_LIBS_USER_ARRAY=()
if [ -n "${R_LIBS_USER_CMD}" ]; then
    # R_LIBS_USER_CMD is defined.

    IFS=':'
    read -r -a R_LIBS_USER_ARRAY <<< "${R_LIBS_USER_CMD}"
    IFS=''
elif [ ${#R_LIBS_USER_DFLT[@]} -gt 0 ]; then
    # R_LIBS_USER_DFLT is defined.

    R_LIBS_USER_ARRAY+=( "${R_LIBS_USER_DFLT[@]}" )
else
    # Neither R_LIBS_USER_CMD nor R_LIBS_USER_DFLT is defined.

    printf 'Warning: undefined directory for R libries; use %s\n' "${HOME}/R/rocker-rstudio" 1>&2
    R_LIBS_USER_ARRAY=( "${HOME}/R/rocker-rstudio" )
fi

# Create a new directory if it does not exist.
for i in "${R_LIBS_USER_ARRAY[@]}"
do
    :
    if [ ! -e "${i}" ]; then
        mkdir -p "${i}"
    fi
done

# Save the directories into R_LIBS_USER.
IFS=':'
R_LIBS_USER="${R_LIBS_USER_ARRAY[*]}"
IFS=''

# Check if WORK_DIR is defined.
if [ -z "${WORK_DIR}" ]; then
    printf 'Warning: undefined current working directory; use %s\n' "${HOME}" 1>&2
    WORK_DIR="${HOME}"
elif [ ! -d "$WORK_DIR" ]; then
    printf 'Error: working directory does not exist: %s\n' "${WORK_DIR}" 1>&2
    help 1
fi

# Check if VIRT_CMD is defined.
if [ -z "${VIRT_CMD}" ]; then
    VIRT_CMD="none"
elif [ "$MODE" != "py" ] && [ "$VIRT_CMD" != "conda" ] && [ "$VIRT_CMD" != "mamba" ] && [ "$VIRT_CMD" != "none" ]; then
    printf 'Error: unknown virtual command: %s\n' "${VIRT_CMD}" 1>&2
    help 1
fi

export SINGULARITYENV_USER=$(id -un)
export SINGULARITYENV_PASSWORD=$(openssl rand -base64 15)

# get unused socket per https://unix.stackexchange.com/a/132524
# tiny race condition between the python & singularity commands
readonly PORT=$(python3 -c 'import socket; s=socket.socket(); s.bind(("", 0)); print(s.getsockname()[1]); s.close()')

# Create temporary directory to be populated with directories to bind-mount in the container where writable file systems are necessary. Adjust path as appropriate for your computing environment.
TMP_WORK_DIR=$(python3 -c 'import tempfile; print(tempfile.mkdtemp())')

# Command to execute.
CMD=()

if [ "${MODE}" = "r" ]; then

    MODE_STR="RStudio Server"

    if [ -n "${VIRT_CMD}" ]; then
        printf 'Warning: virtual command will not be used for %s\n' "${MODE_STR}" 1>&2
    fi

    mkdir -p -m 700 "${TMP_WORK_DIR}"/run "${TMP_WORK_DIR}"/tmp "${TMP_WORK_DIR}"/var/lib/rstudio-server
    cat > "${TMP_WORK_DIR}"/database.conf <<END
provider=sqlite
directory=/var/lib/rstudio-server
END

    # Set OMP_NUM_THREADS to prevent OpenBLAS (and any other OpenMP-enhanced libraries used by R) from spawning more threads than the number of processors allocated to the job.

    # Set R_LIBS_USER to a path specific to rocker/rstudio to avoid conflicts with personal libraries from any R installation in the host environment
    cat > "${TMP_WORK_DIR}"/rsession.sh <<END
#!/bin/sh
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export R_LIBS_USER=${R_LIBS_USER}
exec /usr/lib/rstudio-server/bin/rsession "\${@}"
END

    chmod +x "${TMP_WORK_DIR}"/rsession.sh

    # Do not suspend idle sessions.
    # Alternative to setting session-timeout-minutes=0 in /etc/rstudio/rsession.conf
    # https://github.com/rstudio/rstudio/blob/v1.4.1106/src/cpp/server/ServerSessionManager.cpp#L126
    # export SINGULARITYENV_RSTUDIO_SESSION_TIMEOUT=0
    cat > "${TMP_WORK_DIR}"/rsession.conf <<END
session-timeout-minutes=0
# session-timeout-kill-hours=72
# session-save-action-default=no
# session-default-new-project-dir=/mnt/rprojects
END

    # Export bind paths.
    export SINGULARITY_BIND="${TMP_WORK_DIR}/run:/run,${TMP_WORK_DIR}/tmp:/tmp,${TMP_WORK_DIR}/database.conf:/etc/rstudio/database.conf,${TMP_WORK_DIR}/rsession.conf:/etc/rstudio/rsession.conf,${TMP_WORK_DIR}/rsession.sh:/etc/rstudio/rsession.sh,${TMP_WORK_DIR}/var/lib/rstudio-server:/var/lib/rstudio-server"

    CMD=("${CMD[@]}" rserver --www-port "${PORT}" --server-working-dir "${WORK_DIR}" --server-user "${SINGULARITYENV_USER}" --auth-none=0 --auth-pam-helper-path=pam-helper --auth-stay-signed-in-days=30 --auth-timeout-minutes=0 --rsession-path=/etc/rstudio/rsession.sh)

elif [ "${MODE}" = "py" ]; then

    MODE_STR="Jupyter Lab"

    if [ "${VIRT_CMD}" = "conda" ] || [ "${VIRT_CMD}" = "mamba" ]; then
        CMD=("${VIRT_CMD}" run --live-stream -n base)
    fi

    CMD=("${CMD[@]}" jupyter lab -y --no-browser --port "${PORT}" --notebook-dir "${WORK_DIR}")

fi

# Bind extra directories, if they are present.
IFS=':'
for i in "${BIND_DIR[@]}"
do
    :
    read -r -a paths <<< "$i"
    if test -x "${paths[0]}";
    then
        export SINGULARITY_BIND="${SINGULARITY_BIND},${i}"
    fi
done
IFS=''

cat 2>&1 <<END
1. Create an SSH tunnel between login node and computing node. In a cluster terminal, enter:

    ssh -N -L 8787:localhost:${PORT} ${SINGULARITYENV_USER}@dnaXXX

Notes:
    - If port 8787 is occupied, cancel the command, change port to another unused port between 1024 and 65535 and relaunch the command
    - Do not forget to change dnaXXX to the actual compute node. Use 'Squeue' and look at 'NODELIST(REASON)' to get value of 'XXX'

2. Redirect Rstudio or Jupyter Lab session to your web browser. In a local terminal (i.e not on the cluster), enter:

    ssh -N -L 8787:localhost:8787 username@curnagl.dcsr.unil.ch

Note: do not forget to adapt the port number to the value you chose in 1.

3. Access Rstudio or Jupyter Lab session by entering 'http://localhost:8787' in your web browser.

4. Log in to ${MODE_STR} using the following credentials:

    user: ${SINGULARITYENV_USER}
    password: ${SINGULARITYENV_PASSWORD}

Note: for Jupyter Lab, you need to use the token in this file. Search the file for the word 'token' to find it.

5. When done using ${MODE_STR}, terminate the job by:

    5.1. Exit ${MODE_STR} session ("power" button in top right corner of ${MODE_STR} window)
    5.2. Enter following command on login node:

    scancel -f ${SLURM_JOB_ID}

END

if [ -n "${SINGULARITY_NAME}" ]; then
    module load "${SINGULARITY_NAME}"
fi

singularity exec --nv --cleanenv --env XDG_DATA_HOME=${XDG_DATA_HOME} "${IMAGE}" "${CMD[@]}"

# Only remove temporary folders CAUSE this is a dangerous operation!
if [[ "${TMP_WORK_DIR}" = /tmp* ]]; then
    printf 'Removing the temporary working directory at %s\n' "${TMP_WORK_DIR}" 2>&1
    rm -rf "${TMP_WORK_DIR}"
fi

printf '%s exited\n' "${MODE_STR}" 2>&1
