# CHO perfusion model - development environment
FROM python:3.12-slim

# Same UID/GID as the host user, so files edited/created inside the
# container are owned by you on the host (Linux/Mac). Set in .env.
ARG UID=1000
ARG GID=1000

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    MPLBACKEND=Agg

RUN apt-get update && apt-get install -y --no-install-recommends \
        nano vim git fonts-dejavu-core \
    && rm -rf /var/lib/apt/lists/*

COPY requirements.txt /tmp/requirements.txt
RUN pip install --no-cache-dir -r /tmp/requirements.txt

RUN groupadd -g ${GID} dev 2>/dev/null || true \
    && useradd -m -u ${UID} -g ${GID} -s /bin/bash dev 2>/dev/null || true
USER ${UID}:${GID}

# Code is NOT copied into the image: the project folder is mounted here
WORKDIR /workspace
CMD ["bash"]
