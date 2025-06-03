# OAI Setup and Execution Guide

## 🐳 Building OAI in Docker

To build and run the OAI 5G stack inside Docker containers, follow these steps:

### 1. Build Docker Images

#### Build the base image:
```bash
$ sudo docker build --target ran-base --tag ran-base:latest --file docker/Dockerfile.base.ubuntu20 .
```
#### Build the end-to-end image:
```bash
$ sudo docker build --target e2e-build --tag e2e-build:latest --file docker/Dockerfile.e2e-build.ubuntu20 .
```
### 2. Start and enter Container

````bash
$ sudo docker-compose -f docker/e2e_build_compose.yaml up -d
$ sudo docker exec -ti oai /bin/bash
````

## 📶 Running NR UE
This section shows how to run the NR UE on both the server and client sides using the RF simulator.

### 1. at UE server
````bash
$ cd cmake_targets
$ RFSIMULATOR=server ./ran_build/build/nr-uesoftmodem --rfsim -O ../targets/PROJECTS/NR-SIDELINK/CONF/sl_sync_ref.conf --sl-mode 2 --sa --sync-ref
````
When the UE server is started, you should see logs similar to:
````bash
    [LIBCONFIG] uicc0: 10/10 parameters successfully set, (10 to default value)
    [SIM]   UICC simulation: IMSI=2089900007487, IMEISV=6754567890123413, Ki=fec86ba6eb707ed08905757b1bb44b8f, OPc=c42449363bbad02b66d16bc975d77cc1, DNN=oai, SST=0x01, SD=0xffffff
    Entering ITTI signals handler
    TYPE <CTRL-C> TO TERMINATE
    [HW]   rfsim: sample_rate 61440000.000000
    [HW]   rfsimulator: running as server waiting opposite rfsimulators to connect
    Initializing random number generator, seed 8817415094946870865
    [HW]   [RRU] has loaded RFSIMULATOR device.
    [HW]   No connected device, generating void samples...
    [NR_MAC]   [UE0]PSBCH params adjusted based on RX current timing 0:2. frame_16:0, slot_in_16frames:2
    [NR_MAC]   [UE0]PSBCH params adjusted based on TX current timing 0:6. frame_16:0, slot_in_16frames:6
    [NR_MAC]   [UE0]PSBCH params adjusted based on RX current timing 0:2. NumSSB:0, ssb_slot:0
    [NR_MAC]   [UE0]PSBCH params adjusted based on TX current timing 0:6. NumSSB:0, ssb_slot:8
    [NR_PHY]   ============================================
    [NR_PHY]   [UE0] 0:16 PSBCH Stats: TX 1, RX ok 0, RX not ok 0
    [NR_PHY]   [UE0] 0:16 PSCCH Stats: TX 0, RX ok 0
    [NR_PHY]   [UE0] 0:16 PSSCH/SCI2 Stats: TX 0, RX ok 0, RX not ok 0
    [NR_PHY]   [UE0] 0:16 PSSCH Stats: TX 0, RX ok 0, RX not ok (0/0/0/0)
    [NR_PHY]   [UE0] 0:16 PSFCH Stats: TX 0
    [NR_PHY]   ============================================
    ...
    [NR_PHY]   [UE0] 0:19 PSFCH Stats: TX 0
    [NR_PHY]   ============================================
    [HW]   A client connected, sending the current time
    [NR_PHY]   [UE] 100:17 PSFCH Stats: RX round (20 0 0 0 0), SumRetx 0 TotalTx 20
    [NR_PHY]   ============================================
    [NR_PHY]   [UE0] 128:16 PSBCH Stats: TX 1561, RX ok 0, RX not ok 0
    [NR_PHY]   [UE0] 128:16 PSCCH Stats: TX 23, RX ok 16
    [NR_PHY]   [UE0] 128:16 PSSCH/SCI2 Stats: TX 23, RX ok 16, RX not ok 0
    [NR_PHY]   [UE0] 128:16 PSSCH Stats: TX 23, RX ok 16, RX not ok (0/0/0/0)
````

### 2. at UE client

````bash
$ cd cmake_targets
$ RFSIMULATOR=127.0.0.1 ./ran_build/build/nr-uesoftmodem --rfsim --sl-mode 2 --sa -O ../targets/PROJECTS/NR-SIDELINK/CONF/sl_ue1.conf
````
Log at the UE client, you should see logs similar to:
````bash
    [NR_PHY]   ============================================
    [NR_PHY]   ============================================
    [NR_PHY]   [UE0] 768:9 PSBCH Stats: TX 0, RX ok 703, RX not ok 0
    [NR_PHY]   [UE0] 768:9 PSCCH Stats: TX 34, RX ok 40
    [NR_PHY]   [UE0] 768:9 PSSCH/SCI2 Stats: TX 34, RX ok 40, RX not ok 0
    [NR_PHY]   [UE0] 768:9 PSSCH Stats: TX 34, RX ok 40, RX not ok (0/0/0/0)
    [NR_PHY]   [UE0] 768:9 PSFCH Stats: TX 22
    [NR_PHY]   ============================================
    [NR_PHY]   ============================================
    [NR_PHY]   [UE0] 896:6 PSBCH Stats: TX 0, RX ok 726, RX not ok 0
    [NR_PHY]   [UE0] 896:6 PSCCH Stats: TX 34, RX ok 40
    [NR_PHY]   [UE0] 896:6 PSSCH/SCI2 Stats: TX 34, RX ok 40, RX not ok 0
    [NR_PHY]   [UE0] 896:6 PSSCH Stats: TX 34, RX ok 40, RX not ok (0/0/0/0)
    [NR_PHY]   [UE0] 896:6 PSFCH Stats: TX 22
    [NR_PHY]   ============================================
    [NR_PHY]   ============================================
````

## 🔄 Rebuilding the Source Code

````bash
$ sudo docker build --target ran-build --tag e2e-build:latest --file docker/Dockerfile.e2e-build.ubuntu20 .`
````


## 📶 Running server and client on different container
This section shows how to run the NR UE on both the server and client sides in different docker container.

### 1. start container
$ docker-compose -f docker/e2e_build_compose.yaml up -d

### 1. at UE server
````bash
$ docker exec -ti server bash
$ RFSIMULATOR=server ./cmake_targets/ran_build/build/nr-uesoftmodem --rfsim -O targets/PROJECTS/NR-SIDELINK/CONF/sl_sync_ref.conf --sl-mode 2 --sa --sync-ref > server.log 2>&1 &
````

### 2. at UE client-01
````bash
$ docker exec -ti client-01 bash
$ RFSIMULATOR=172.28.0.2 ./cmake_targets/ran_build/build/nr-uesoftmodem --rfsim --sl-mode 2 --sa -O targets/PROJECTS/NR-SIDELINK/CONF/sl_ue1.conf > client.log 2>&1 &
````
### 3. ping between server and client use oai_tun
ping from server to client-01
````bash
$ ping 10.0.0.2

PING 10.0.0.2 (10.0.0.2) 56(84) bytes of data.
64 bytes from 10.0.0.2: icmp_seq=1 ttl=64 time=10.7 ms
64 bytes from 10.0.0.2: icmp_seq=2 ttl=64 time=9.78 ms
64 bytes from 10.0.0.2: icmp_seq=3 ttl=64 time=10.1 ms
64 bytes from 10.0.0.2: icmp_seq=4 ttl=64 time=6.80 ms
64 bytes from 10.0.0.2: icmp_seq=5 ttl=64 time=11.2 ms
64 bytes from 10.0.0.2: icmp_seq=6 ttl=64 time=9.64 ms
64 bytes from 10.0.0.2: icmp_seq=7 ttl=64 time=11.2 ms
64 bytes from 10.0.0.2: icmp_seq=8 ttl=64 time=9.37 ms
````


