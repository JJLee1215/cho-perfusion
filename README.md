# CHO perfusion model — Docker dev environment

The project folder is **mounted** into the container at `/workspace`
(not copied). Editing a file inside the container changes it on your
computer, and vice versa — no rebuild needed.

## 1. First time (build + start)
```bash
docker compose up -d --build
```

## 2. Enter the container
```bash
docker compose exec cho bash
```
Inside:
```bash
python cho_perfusion_verification.py   # run (writes verification_rk4.png here)
nano cho_perfusion_verification.py     # edit (also vim)
```
The PNG appears in the same folder on your computer.

You can also edit with VS Code on your computer (or VS Code
"Dev Containers: Attach to Running Container") — same files.

## 3. Stop / restart
```bash
docker compose stop      # stop
docker compose start     # start again
docker compose down      # remove container (your files stay)
```

## Rebuild only when packages change
Edit `requirements.txt`, then `docker compose up -d --build`.

## Linux/Mac: file ownership
Put your ids in `.env` (`id -u`, `id -g`) before the first build,
so files created in the container belong to you.
