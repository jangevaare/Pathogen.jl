# Run in the folder containing pairs.csv with EpiILMCT installed.
x <- read.csv("pairs.csv")
# Supply the downloaded archive to verify the 15 bundled rows.
verify_contacts <- function(archive) {
    key <- "scc2034_kilifi_all_contacts_within_households.csv"
    records <- read.csv(unz(archive,key))
    r <- subset(records,h1=="L" & h2=="L")
    id <- sort(unique(c(r$m1,r$m2)))
    pairs <- data.frame(first_id=match(pmin(r$m1,r$m2),id),
                        second_id=match(pmax(r$m1,r$m2),id))
    check <- aggregate(list(encounters=rep(1,nrow(r)),seconds=r$duration), pairs, sum)
    check <- check[order(check$first_id,check$second_id),]
    stopifnot(nrow(r)==1365, length(id)==6, all(as.matrix(check)==as.matrix(x)))
}

C <- D <- matrix(0,6,6)
ij <- as.matrix(x[,c("first_id","second_id")])
C[ij] <- x$encounters / mean(x$encounters)
D[ij] <- x$seconds / mean(x$seconds)
C <- C + t(C)
D <- D + t(D)
stopifnot(sum(x$encounters)==1365, sum(x$seconds)==63360)

# One imported case at time zero. Count infection exposure through
# the final removal, including three people with no acquisition.
for (q in c(0,0.5,1)) {
    W <- q*C + (1-q)*D
    infection <- c(2,Inf,Inf,Inf,0,1)
    removal <- c(5,Inf,Inf,Inf,3,4)
    data <- EpiILMCT::as.epidat(type="SIR",kerneltype="network",
        network=W,network.type="random",id.individual=1:6,
        inf.time=infection,rem.time=removal)
    ll <- EpiILMCT::loglikelihoodepiILM(data,
        control.sus=list(0.1,matrix(1,6,1),1), delta=c(1,0.5), spark=0)
    # Independent exposure sum over the five unit intervals.
    exposure <- 0
    for (t in 0:4) {
        active <- infection <= t & removal > t
        exposure <- exposure + sum(W[active, infection > t])
    }
    pressure <- W[5,1]+W[6,1]
    expected <- log(0.1*W[5,6]) + log(0.1*pressure) - 0.1*exposure +
                3*log(0.5) - 9*0.5
    stopifnot(abs(ll-expected)<1e-10)
    print(c(count_share=q, from_E=W[5,1]/pressure, loglik=ll),digits=12)
}
