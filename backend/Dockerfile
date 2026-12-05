# The Streamlit dashboard. Build from the repo root so backend/ and vqe/ are in context:
#   docker build -f backend/Dockerfile -t vqe .
FROM python:3.12-slim

ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    MPLBACKEND=Agg

WORKDIR /srv

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY vqe/ vqe/
COPY backend/app/ backend/app/
COPY streamlit_app.py .

EXPOSE 8000

# One process: the simulator cache is per-process, so the fake backends
# (~55 MB and ~0.7s each) are built once and shared by every session.
CMD ["sh", "-c", "streamlit run streamlit_app.py --server.address 0.0.0.0 --server.port ${PORT:-8000} --server.headless true"]
