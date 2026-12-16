FROM python:3.12-slim
# system libraries needed by rasterio (expat) and OpenCV (glib, GL)
RUN apt-get update && apt-get install -y --no-install-recommends libexpat1 libglib2.0-0 libgl1 \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /app
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt
COPY server.py lidar2mesh.py ./
COPY static ./static
# fail the build if any compiled dependency cannot load
RUN python -c "import laspy, lazrs, numpy, scipy.ndimage, shapely, rasterio.features, pyfqmr, triangle, collada, cv2, flask, pyproj, mapbox_vector_tile; print('imports ok')"
ENV HOST=0.0.0.0 PORT=8765 SITE3D_DATA=/data
VOLUME /data
EXPOSE 8765
CMD ["python", "server.py"]
