FROM feiler98/utiltosica

RUN mkdir -p /scratch/tmp/feiler/MultOmics_Atlas_fuse
WORKDIR /scratch/tmp/feiler/MultOmics_Atlas_fuse

COPY . .

# . . means from our computer into our container
RUN pip install --no-cache-dir -r requirements.txt
CMD ["python3", "/scratch/tmp/feiler/MultOmics_Atlas_fuse/main.py"]